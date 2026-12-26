/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A structure's facts and its Entities group (plugin › Scene › Facts): one pass over its units, run off the frame by
// the scene model and cached by the structure node's version.

import { Column } from '@molstar/core/data/db/column';
import { Segmentation } from '@molstar/core/data/int';
import { SpacegroupCell } from '@molstar/core/math/geometry';
import { Color } from '@molstar/core/util/color';
import { ModelSymmetry } from '@molstar/model/formats/structure/property/symmetry';
import {
  SaccharideColors,
  type SaccharideComponent,
  SaccharideShape,
  getSaccharideShape,
  isSaccharideShapeDivided,
  UnknownSaccharideComponent,
} from '@molstar/model/model/structure/structure/carbohydrates/constants';
import { MmcifFormat } from '@molstar/model/formats/structure/mmcif';
import { Model } from '@molstar/model/model/structure/model/model';
import type { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import { oneLine } from '../security/text.js';
import type { Address } from '../selection/types.js';
import { OrderedSet } from '@molstar/core/data/int';
import { chainNames, inRow, type Numbering, residueNames } from '../selection/words.js';
import { categoriesOf, polymerLengths } from './look-facts.js';
import type { SceneFacts, SceneNode, SceneSaccharide, SnfgShape } from './scene-types.js';

const WaterNames = new Set(['HOH', 'WAT', 'H2O', 'DOD', 'SOL', 'TIP3', 'TIP']);

interface ChainFact {
  readonly id: string;
  readonly label: string;
  readonly entity: string;
  atoms: number;
  residues: number;
}

/** A leaf of the Entities group (plugin › Scene › Entities): a chain instance, or a ligand's or saccharide's residue. */
export interface EntityLeaf {
  readonly entity: string;
  /** The id's segment after the entity: `<label_asym_id>[ <operator>]`, then `/<auth_seq_id><ins>` for a residue. */
  readonly key: string;
  readonly kind: 'chain' | 'residue';
  readonly label: string;
  readonly saccharide?: SceneSaccharide;
  atoms: number;
}

/** What one pass over a structure's units collects: the facts, the chains' counts, the Entities group's leaves. */
export interface StructureSurvey {
  readonly facts: SceneFacts;
  readonly chains: readonly (ChainFact & { readonly entityLabel: string })[];
  readonly leaves: readonly EntityLeaf[];
}

/** Counts, chains, entities, ligands and the Entities group's leaves of `structure`, in one pass over its atomic units. */
export function surveyStructure(structure: Structure, numbering: Numbering): StructureSurvey {
  let residues = 0;
  const chains = new Map<string, ChainFact>();
  const ligands = new Map<string, number>();
  const entityKeys = new Map<string, { id: string; label: string; kind: string }>();
  const leaves = new Map<string, EntityLeaf>();
  /** A branched entity's saccharides, for its name when it has no description. */
  const composition = new Map<string, Map<string, number> | null>();
  /** The instance (model, chain, operator) a branched entity's composition is counted in: one, not every copy. */
  const counted = new Map<string, string>();

  const copies = hasCopies(structure);

  for (const unit of structure.units) {
    const model = unit.model;
    const entities = model.entities;
    if (!Unit.isAtomic(unit)) continue;
    const {
      chainAtomSegments,
      residueAtomSegments,
      chains: chainTable,
      atoms,
      residues: residueTable,
    } = model.atomicHierarchy;
    const elements = unit.elements;
    if (elements.length === 0) continue;
    const op = unit.conformation.operator;
    // the one in place is named too beside other copies
    const opText = copies ? ` | ${op.name}` : '';
    const sugarMap = model.properties.saccharideComponentMap;

    // a unit may hold several chains (the engine joins waters and ions): each its own
    const chainIt = Segmentation.transientSegments(chainAtomSegments, elements);
    while (chainIt.hasNext) {
      const chainSegment = chainIt.move();
      const chainIndex = chainSegment.index;
      const chainId = chainTable.auth_asym_id.value(chainIndex);
      const labelAsym = chainTable.label_asym_id.value(chainIndex);
      const entityId = chainTable.label_entity_id.value(chainIndex);
      const label = op.isIdentity ? chainId : `${chainId} ${op.name}`;
      const key = `${model.id}|${chainId}|${entityId}|${op.name}`;
      let chain = chains.get(key);
      if (!chain) {
        chain = { id: chainId, label, entity: entityId, atoms: 0, residues: 0 };
        chains.set(key, chain);
      }
      chain.atoms += chainSegment.end - chainSegment.start;

      const entityIndex = entities.getEntityIndex(entityId);
      const entityKind = entityIndex >= 0 ? entities.data.type.value(entityIndex) : 'unknown';
      const entityKey = `${model.id}|${entityId}`;
      if (!entityKeys.has(entityKey)) {
        const description = entityIndex >= 0 ? entities.data.pdbx_description.value(entityIndex).join(', ') : '';
        entityKeys.set(entityKey, {
          id: entityId,
          label: oneLine(description || `Entity ${entityId}`),
          kind: entityKind,
        });
        if (!description && entityKind === 'branched' && !composition.has(entityId))
          composition.set(entityId, new Map());
      }

      // the leaves: a chain instance, but a ligand's or a saccharide's residues (one per instance)
      const chainKey = entitiesChainKey(labelAsym, copies ? op.name : undefined);
      const chainText = inRow(chainNames(labelAsym, chainId, numbering));
      const perResidue = entityKind === 'non-polymer' || entityKind === 'branched';
      if (!perResidue) {
        const id = `${entityId}/${chainKey}`;
        if (!leaves.has(id))
          leaves.set(id, { entity: entityId, key: chainKey, kind: 'chain', label: chainText + opText, atoms: 0 });
        leaves.get(id)!.atoms += chainSegment.end - chainSegment.start;
      }

      const residueIt = Segmentation.transientSegments(residueAtomSegments, elements, chainSegment);
      const sugars = entityKind === 'branched' ? sugarMap : undefined;
      while (residueIt.hasNext) {
        const segment = residueIt.move();
        residues++;
        chain.residues++;
        if (!perResidue) continue;
        const name = atoms.label_comp_id.value(residueAtomSegments.offsets[segment.index]);
        if (WaterNames.has(name)) continue;
        if (entityKind === 'non-polymer') ligands.set(name, (ligands.get(name) ?? 0) + 1);
        const r = segment.index;
        const auth = residueTable.auth_seq_id.value(r);
        const hasSeq = residueTable.label_seq_id.valueKind(r) === Column.ValueKinds.Present;
        const seq = hasSeq ? residueTable.label_seq_id.value(r) : undefined;
        const ins = residueTable.pdbx_PDB_ins_code.value(r);
        const leafKey = `${chainKey}${residueKey(auth, ins)}`;
        const id = `${entityId}/${leafKey}`;
        const had = leaves.get(id);
        if (had) {
          had.atoms += segment.end - segment.start;
          continue;
        }
        const component = sugars ? (sugars.get(name) ?? UnknownSaccharideComponent) : undefined;
        const names = composition.get(entityId);
        const instance = `${model.id}|${chainKey}`;
        if (names && component && !counted.has(entityId)) counted.set(entityId, instance);
        if (names && component && counted.get(entityId) === instance) {
          // the composition reads cleanly only when every residue is a known saccharide
          if (component === UnknownSaccharideComponent) composition.set(entityId, null);
          else names.set(component.abbr, (names.get(component.abbr) ?? 0) + 1);
        }
        const chemName = model.properties.chemicalComponentMap.get(name)?.name;
        leaves.set(id, {
          entity: entityId,
          key: leafKey,
          kind: 'residue',
          atoms: segment.end - segment.start,
          label: `${inRow(residueNames(name, seq, auth, ins, numbering))} | ${chainText}${opText}`,
          ...(component ? { saccharide: saccharideSymbol(component, name, chemName) } : {}),
        });
      }
    }
  }

  const entityLabels = new Map<string, string>();
  for (const e of entityKeys.values()) {
    const names = composition.get(e.id);
    if (names && names.size) e.label = compositionName(names);
    if (!entityLabels.has(e.id)) entityLabels.set(e.id, e.label);
  }
  const chainList = [...chains.values()];
  return {
    facts: {
      atoms: structure.elementCount,
      residues,
      models: structure.models.length,
      chains: chainList.map((c) => ({ id: c.id, label: c.label, entity: c.entity })),
      entities: [...entityKeys.values()],
      ligands: [...ligands].map(([name, count]) => ({ name, label: name, count })),
      ...crystal(structure),
      ...(structure.models.length === 1 && Model.hasPdbId(structure.models[0]) ? { pdbEntry: true as const } : {}),
      ...(structure.models.length === 1 && Model.probablyHasDensityMap(structure.models[0])
        ? { densityMap: true as const }
        : {}),
      ...(listsAssemblies(structure) ? { assemblies: true as const } : {}),
      ...withPolymers(structure),
      ...withCategories(structure),
    },
    chains: chainList.map((c) => ({ ...c, entityLabel: entityLabels.get(c.entity) ?? c.entity })),
    leaves: [...leaves.values()],
  };
}

/** The polymers' longest sequences, where the structure has a polymer. */
function withPolymers(structure: Structure) {
  const lengths = polymerLengths(structure);
  return lengths.protein || lengths.nucleic ? { polymerLengths: lengths } : {};
}

/** The first model's mmCIF categories, where it has any. */
function withCategories(structure: Structure) {
  const categories = categoriesOf(structure.models[0]);
  return categories.length ? { categories } : {};
}

/** The file lists assemblies, or the model is integrative (cheap: the table's presence, not its rows' meaning). */
function listsAssemblies(structure: Structure): boolean {
  const model = structure.models[0];
  if (!model) return false;
  if (Model.isIntegrative(model)) return true;
  return MmcifFormat.is(model.sourceData) && model.sourceData.data.db.pdbx_struct_assembly.details.isDefined;
}

/** The structure's crystal cell, when it has one (`spaceGroup`: its name). */
function crystal(structure: Structure): { spaceGroup?: string } {
  const symmetry = structure.models[0] && ModelSymmetry.Provider.get(structure.models[0]);
  return symmetry && !SpacegroupCell.isZero(symmetry.spacegroup.cell) ? { spaceGroup: symmetry.spacegroup.name } : {};
}

/** A branched entity's name from its saccharides (`Man3GlcNAc2`): the most first, then by abbreviation. */
function compositionName(names: ReadonlyMap<string, number>) {
  return [...names]
    .sort((a, b) => b[1] - a[1] || (a[0] < b[0] ? -1 : 1))
    .map(([abbr, n]) => (n > 1 ? `${abbr}${n}` : abbr))
    .join('');
}

const ShapeNames: Partial<Record<SaccharideShape, SnfgShape>> = {
  [SaccharideShape.FilledSphere]: 'sphere',
  [SaccharideShape.FilledCube]: 'cube',
  [SaccharideShape.CrossedCube]: 'crossed-cube',
  [SaccharideShape.DividedDiamond]: 'divided-diamond',
  [SaccharideShape.FilledCone]: 'cone',
  [SaccharideShape.DevidedCone]: 'divided-cone',
  [SaccharideShape.FlatBox]: 'flat-box',
  [SaccharideShape.FilledStar]: 'star',
  [SaccharideShape.FilledDiamond]: 'diamond',
  [SaccharideShape.FlatDiamond]: 'flat-diamond',
  [SaccharideShape.FlatHexagon]: 'flat-hexagon',
  [SaccharideShape.Pentagon]: 'pentagon',
};

/** A chemical component's name as SNFG's tooltips write it (`beta-D-mannopyranose` → `β-D-mannopyranose`). */
const prettyName = (name: string) =>
  name
    .toLowerCase()
    .replace(/\balpha-/g, 'α-')
    .replace(/\bbeta-/g, 'β-');

/**
 * A saccharide's SNFG symbol from the engine's carbohydrate constants (plugin › Scene › Entities): its type's shape,
 * its color, a divided shape's second half the engine's secondary color (as its carbohydrate symbols draw it).
 */
export function saccharideSymbol(component: SaccharideComponent, compId: string, chemName?: string): SceneSaccharide {
  const shape = ShapeNames[getSaccharideShape(component.type)] ?? 'flat-hexagon';
  const colors = [Color.toHexStyle(component.color)];
  if (isSaccharideShapeDivided(component.type)) colors.push(Color.toHexStyle(SaccharideColors.Secondary));
  const name = chemName ? prettyName(chemName) : component.name;
  return { shape, colors, abbr: component.abbr, name: `${name} (${compId})` };
}

/** Whether the structure has moved copies: its chains' rows are then each a copy's, the one in place too. */
export const hasCopies = (structure: Structure) => structure.units.some((u) => !u.conformation.operator.isIdentity);

/** The atoms hidden of each leaf (`<entity>/<key>`), of the atoms hidden of the structure. */
export function hiddenLeaves(hidden: StructureElement.Loci | undefined): ReadonlyMap<string, number> {
  const out = new Map<string, number>();
  if (!hidden) return out;
  const copies = hasCopies(hidden.structure);
  for (const { unit, indices } of hidden.elements) {
    if (!Unit.isAtomic(unit)) continue;
    const { chainAtomSegments, residueAtomSegments, chains, residues } = unit.model.atomicHierarchy;
    const { entities } = unit.model;
    let residue = -1;
    let id = '';
    for (let i = 0, n = OrderedSet.size(indices); i < n; i++) {
      const e = unit.elements[OrderedSet.getAt(indices, i)];
      const r = residueAtomSegments.index[e];
      if (r !== residue) {
        residue = r;
        const c = chainAtomSegments.index[e];
        const entity = chains.label_entity_id.value(c);
        const at = entities.getEntityIndex(entity);
        const kind = at >= 0 ? entities.data.type.value(at) : 'unknown';
        id = `${entity}/${entitiesChainKey(chains.label_asym_id.value(c), copies ? unit.conformation.operator.name : undefined)}`;
        if (kind === 'non-polymer' || kind === 'branched')
          id += residueKey(residues.auth_seq_id.value(r), residues.pdbx_PDB_ins_code.value(r));
      }
      out.set(id, (out.get(id) ?? 0) + 1);
    }
  }
  return out;
}

/** A residue's segment in an Entities row's id. */
const residueKey = (auth: number, ins: string) => `/${auth}${encodeURIComponent(ins)}`;

/**
 * A chain's id segment in an Entities row's id: its label id and operator, each URI-encoded so neither a `/` nor a
 * space in them (a composite operator, `1_555 2_555`) breaks the id apart (`entitiesRowSelect` decodes them).
 */
export function entitiesChainKey(labelAsym: string, operator?: string): string {
  const asym = encodeURIComponent(labelAsym);
  return operator === undefined ? asym : `${asym} ${encodeURIComponent(operator)}`;
}

/** The structure of an Entities row's id (`<structure>/entities/…`), undefined for any other id. */
export function entitiesRowStructure(id: string): string | undefined {
  const at = id.indexOf('/entities/');
  return at > 0 ? id.slice(0, at) : undefined;
}

/** A copy's row (`…/<entity>/<chain> <operator>[/<residue>]`) in parts; undefined for a row of every copy. */
export function entitiesRowCopy(id: string): { chain: string; operator: string; everyCopy: string } | undefined {
  const m = /^(.*\/entities\/[^/]+\/[^/ ]+) ([^/ ]+)(\/[^/]+)?$/.exec(id);
  return m ? { chain: m[1], operator: decodeURIComponent(m[2]), everyCopy: m[1] + (m[3] ?? '') } : undefined;
}

/** The operators of the copies of a chain (its row's id without an operator) in the structure. */
export function copiesOf(structure: Structure, chain: string): string[] {
  const [entity, asym] = chain.slice(chain.indexOf('/entities/') + '/entities/'.length).split('/');
  const out = new Set<string>();
  for (const u of structure.units) {
    if (!Unit.isAtomic(u) || out.has(u.conformation.operator.name)) continue;
    const { chainAtomSegments, chains } = u.model.atomicHierarchy;
    for (let i = 0, prev = -1; i < u.elements.length; i++) {
      const c = chainAtomSegments.index[u.elements[i]];
      if (c === prev) continue;
      prev = c;
      if (
        encodeURIComponent(chains.label_entity_id.value(c)) !== entity ||
        encodeURIComponent(chains.label_asym_id.value(c)) !== asym
      )
        continue;
      out.add(u.conformation.operator.name);
      break;
    }
  }
  return [...out];
}

/** Whether a row holds all of another (its entity, its chain, its chain's every copy), whatever the structure shows. */
export function entitiesRowCovers(id: string, other: string): boolean {
  if (id === other) return true;
  const every = entitiesRowCopy(other)?.everyCopy;
  return other.startsWith(`${id}/`) || id === every || !!every?.startsWith(`${id}/`);
}

/**
 * An Entities row's atoms (`<structure>/entities/<entity>[/<chain>[/<residue>]]`) as an expression: its entity, its
 * chain by label id and operator, its residue by author number and insertion code. Plain JSON: the ids compared as
 * strings, which a query's text would read as numbers. Undefined for any other id.
 */
export function entitiesRowSelect(id: string): Address | undefined {
  const structure = entitiesRowStructure(id);
  if (structure === undefined) return undefined;
  // the parts are URI-encoded (`entitiesChainKey`): a `/` or a space splits only between them
  const parts = id.slice(structure.length + '/entities/'.length).split('/');
  if (parts.length > 3) return undefined;
  const [entity, chain, residue] = parts.map((p, i) => (i === 1 ? p : decodeURIComponent(p)));
  if (!entity) return undefined;
  const prop = (property: string) => ({ head: { name: `structure-query.atom-property.${property}` } });
  const eq = (property: string, value: string | number) => ({
    head: { name: 'core.rel.eq' },
    args: [prop(property), value],
  });
  const and = (tests: object[]) => (tests.length === 1 ? tests[0] : { head: { name: 'core.logic.and' }, args: tests });
  const args: Record<string, unknown> = { 'entity-test': eq('macromolecular.label_entity_id', entity) };
  if (chain) {
    const [asym, op, more] = chain.split(' ').map(decodeURIComponent);
    if (more !== undefined) return undefined;
    const tests = [eq('macromolecular.label_asym_id', asym)];
    if (op) tests.push(eq('core.operator-name', op));
    args['chain-test'] = and(tests);
  }
  if (residue) {
    const m = /^(-?\d+)(.*)$/.exec(residue);
    if (!m) return undefined;
    args['residue-test'] = and([
      eq('macromolecular.auth_seq_id', Number(m[1])),
      eq('macromolecular.pdbx_PDB_ins_code', m[2]),
    ]);
  }
  return { expression: { head: { name: 'structure-query.generator.atom-groups' }, args } } as Address;
}

/**
 * The Entities group's rows of a structure node (F-SCENE-7): an `entity` row per entity, its leaves under it
 * (`children(<entity row>)`): a polymer's or water's chains (`A [B in the file]` where its ids differ), a ligand's or a
 * branched entity's residues, one per instance (`HEM 508 | A [B in the file]`; a saccharide with its SNFG symbol). Ids are
 * `<structure>/entities/<entity>`, `…/<label_asym_id>[ <operator>]` and `…/<auth_seq_id><ins>`, each part URI-encoded
 * (`entitiesChainKey`).
 */
export function entityRows(
  structure: SceneNode,
  survey: StructureSurvey,
  hidden: ReadonlyMap<string, number> = new Map(),
): { entities: SceneNode[]; chains: Map<string, SceneNode[]> } {
  const entities: SceneNode[] = [];
  const chains = new Map<string, SceneNode[]>();
  // an entity's eye is its leaves': their atoms and those hidden
  const sums = new Map<string, { atoms: number; hidden: number }>();
  for (const leaf of survey.leaves) {
    const s = sums.get(leaf.entity) ?? { atoms: 0, hidden: 0 };
    s.atoms += leaf.atoms;
    s.hidden += hidden.get(`${leaf.entity}/${leaf.key}`) ?? 0;
    sums.set(leaf.entity, s);
  }
  for (const e of survey.facts.entities) {
    const id = `${structure.id}/entities/${encodeURIComponent(e.id)}`;
    if (chains.has(id)) continue;
    const s = sums.get(e.id);
    entities.push(row(id, 'entity', structure, structure.id, e.label, s?.atoms ?? 0, s?.hidden ?? 0));
    chains.set(id, []);
  }
  for (const leaf of survey.leaves) {
    const parent = `${structure.id}/entities/${encodeURIComponent(leaf.entity)}`;
    const list = chains.get(parent);
    if (!list) continue;
    const off = hidden.get(`${leaf.entity}/${leaf.key}`) ?? 0;
    const node = row(`${parent}/${leaf.key}`, leaf.kind, structure, parent, leaf.label, leaf.atoms, off);
    list.push(leaf.saccharide ? { ...node, saccharide: leaf.saccharide } : node);
  }
  return { entities, chains };
}

/** A row's eye says its atoms: `visible` with none hidden (`contents.set-visibility`), `partly` with some. */
function row(
  id: string,
  kind: 'entity' | 'chain' | 'residue',
  structure: SceneNode,
  parent: string,
  label: string,
  atoms: number,
  hidden: number,
): SceneNode {
  const partly = hidden > 0 && hidden < atoms ? { partly: { shown: atoms - hidden, atoms } } : {};
  const { version } = structure;
  return { id, kind, parent, group: 'entities', label, tags: [], visible: !hidden, ...partly, state: 'ok', version };
}
