/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A structure's facts and its Entities group (plugin › Scene › Facts): one pass over its units, run off the frame by
// the scene model and cached by the structure node's version.

import { Segmentation } from '@molstar/core/data/int';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import type { SceneFacts, SceneNode } from './scene-types.js';

const WaterNames = new Set(['HOH', 'WAT', 'H2O', 'DOD', 'SOL', 'TIP3', 'TIP']);

interface ChainFact {
  readonly id: string;
  readonly label: string;
  readonly entity: string;
  atoms: number;
  residues: number;
}

/** What one pass over a structure's units collects: the facts, and the chains' counts the Entities group lists. */
export interface StructureSurvey {
  readonly facts: SceneFacts;
  readonly chains: readonly (ChainFact & { readonly entityLabel: string })[];
}

/** Counts, chains, entities and ligands of `structure`, in one pass over its atomic units. */
export function surveyStructure(structure: Structure): StructureSurvey {
  let residues = 0;
  const chains = new Map<string, ChainFact>();
  const ligands = new Map<string, number>();
  const entityKeys = new Map<string, { id: string; label: string; kind: string }>();

  for (const unit of structure.units) {
    const model = unit.model;
    const entities = model.entities;
    if (!Unit.isAtomic(unit)) continue;
    const { chainAtomSegments, residueAtomSegments, chains: chainTable, atoms } = model.atomicHierarchy;
    const elements = unit.elements;
    if (elements.length === 0) continue;

    const chainIndex = chainAtomSegments.index[elements[0]];
    const chainId = chainTable.auth_asym_id.value(chainIndex);
    const entityId = chainTable.label_entity_id.value(chainIndex);
    const op = unit.conformation.operator;
    const label = op.isIdentity ? chainId : `${chainId} ${op.name}`;
    const key = `${model.id}|${chainId}|${entityId}|${op.name}`;
    let chain = chains.get(key);
    if (!chain) {
      chain = { id: chainId, label, entity: entityId, atoms: 0, residues: 0 };
      chains.set(key, chain);
    }
    chain.atoms += elements.length;

    const entityIndex = entities.getEntityIndex(entityId);
    const entityKind = entityIndex >= 0 ? entities.data.type.value(entityIndex) : 'unknown';
    const entityKey = `${model.id}|${entityId}`;
    if (!entityKeys.has(entityKey)) {
      const description = entityIndex >= 0 ? entities.data.pdbx_description.value(entityIndex).join(', ') : '';
      entityKeys.set(entityKey, { id: entityId, label: description || `Entity ${entityId}`, kind: entityKind });
    }

    const residueIt = Segmentation.transientSegments(residueAtomSegments, elements);
    const countLigands = entityKind === 'non-polymer';
    while (residueIt.hasNext) {
      const segment = residueIt.move();
      residues++;
      chain.residues++;
      if (!countLigands) continue;
      const name = atoms.label_comp_id.value(residueAtomSegments.offsets[segment.index]);
      if (WaterNames.has(name)) continue;
      ligands.set(name, (ligands.get(name) ?? 0) + 1);
    }
  }

  const entityLabels = new Map<string, string>();
  for (const e of entityKeys.values()) if (!entityLabels.has(e.id)) entityLabels.set(e.id, e.label);
  const chainList = [...chains.values()];
  return {
    facts: {
      atoms: structure.elementCount,
      residues,
      models: structure.models.length,
      chains: chainList.map((c) => ({ id: c.id, label: c.label, entity: c.entity })),
      entities: [...entityKeys.values()],
      ligands: [...ligands].map(([name, count]) => ({ name, label: name, count })),
    },
    chains: chainList.map((c) => ({ ...c, entityLabel: entityLabels.get(c.entity) ?? c.entity })),
  };
}

/**
 * The Entities group's rows of a structure node (F-SCENE-7): an `entity` row per entity, its `chain` rows under it
 * (`children(<entity row>)`). Ids are `<structure>/entities/<entity>` and `<structure>/entities/<entity>/<chain label>`.
 */
export function entityRows(
  structure: SceneNode,
  survey: StructureSurvey,
  hidden: ReadonlySet<string> = new Set(),
): { entities: SceneNode[]; chains: Map<string, SceneNode[]> } {
  const entities: SceneNode[] = [];
  const chains = new Map<string, SceneNode[]>();
  for (const e of survey.facts.entities) {
    const id = `${structure.id}/entities/${e.id}`;
    entities.push(row(id, 'entity', structure, structure.id, e.label, !hidden.has(id)));
    chains.set(id, []);
  }
  for (const c of survey.chains) {
    const parent = `${structure.id}/entities/${c.entity}`;
    const list = chains.get(parent);
    if (!list) continue;
    const id = `${parent}/${c.label}`;
    list.push(row(id, 'chain', structure, parent, c.label, !hidden.has(id) && !hidden.has(parent)));
  }
  return { entities, chains };
}

/** A row's `visible`: its contents not hidden (`contents.set-visibility`); the structure's eye is the structure's. */
function row(
  id: string,
  kind: 'entity' | 'chain',
  structure: SceneNode,
  parent: string,
  label: string,
  visible: boolean,
): SceneNode {
  return { id, kind, parent, group: 'entities', label, tags: [], visible, state: 'ok', version: structure.version };
}
