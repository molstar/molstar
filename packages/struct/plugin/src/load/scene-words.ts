/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a scene's nodes hold, in words for who sees no picture (viewer › Hosts › A scene in a page, `describe()`): a
// component's atoms, a measurement's value and ends, a document's drawn things. Places are said as a paper says them,
// chain first ("A TYR 134 OH"), in the person's numbering; never an index or a ref. Every name out of a file, a document
// or a person goes through `nameInWords`, every text through `oneLine`: neither makes a line of its own.

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { Mat4, Quat, Vec3 } from '@molstar/core/math/linear-algebra';
import { radToDeg } from '@molstar/core/math/misc';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { Structure } from '@molstar/model/model/structure/structure/structure';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import type {
  PrimitiveBuilderContext,
  PrimitivePoint,
  PrimitiveReading,
  PrimitiveShapeKind,
} from '@molstar/mvs/components/primitives';
import { isCriteriaName } from '@molstar/mvs/helpers/row-label';
import type { Volume } from '@molstar/model/model/volume';
import type { CustomLabelProps } from '@molstar/mvs/components/custom-label/representation';
import type { MeasurementInfo } from '../features/measurement/read.js';
import { componentTargetOf } from '../features/component/target.js';
import { hiddenContentsOf } from '../models/scene.js';
import { sceneDisplayLabels } from '../models/scene-labels.js';
import type { StructPlugin, StructPluginInternals } from '../plugin-types.js';
import type { Ref } from '../models/scene-types.js';
import { nameInWords, oneLine, quoted } from '../security/text.js';
import { structureRef } from '../selection/pick.js';
import { countsOf } from '../selection/reader.js';
import { lociRuns, lociWords, type Numbering } from '../selection/words.js';

const engineOf = (plugin: StructPlugin) => (plugin as StructPluginInternals).host.engine;
const many = (n: number, one: string) => `${n} ${one}${n === 1 ? '' : 's'}`;

/** A label or a description is cut past this many characters. */
const LongName = 80;

/** Each structure's name; of one name the second and later are numbered ("1CRN (2)"). */
export function structureNames(plugin: StructPlugin): ReadonlyMap<Ref, string> {
  const structures = plugin.models.scene.roots.value.filter((n) => n.kind === 'structure');
  return sceneDisplayLabels(structures.map((n) => ({ ...n, label: nameInWords(n.label, LongName) })));
}

/** The residues said by name; more of them are ranges and a count. */
const Named = 6;

interface ResidueAt {
  readonly name: string;
  readonly atoms: number;
  /** All of it that is in its unit. */
  readonly isWhole: boolean;
  /** Its one atom's name, of a residue that has more. */
  readonly atom?: string;
  /** Its alternative position, where all of its atoms here are of one and it has others. */
  readonly alternate?: string;
}

/** Each residue of a few atoms, `undefined` for more than `max` or for what has no residues (a coarse model). */
function residuesAt(loci: StructureElement.Loci, numbering: Numbering, max: number): ResidueAt[] | undefined {
  const out: ResidueAt[] = [];
  for (const { unit, indices } of loci.elements) {
    if (!Unit.isAtomic(unit)) return undefined;
    const { residueIndex, elements, model } = unit;
    const { residueAtomSegments, atoms } = model.atomicHierarchy;
    const n = OrderedSet.size(indices);
    for (let i = 0; i < n; ) {
      if (out.length === max) return undefined;
      const e = elements[OrderedSet.getAt(indices, i)];
      const residue = residueIndex[e];
      let j = i + 1;
      while (j < n && residueIndex[elements[OrderedSet.getAt(indices, j)]] === residue) j++;
      const [run] = lociRuns(
        StructureElement.Loci(loci.structure, [
          { unit, indices: OrderedSet.ofSingleton(OrderedSet.getAt(indices, i)) },
        ]),
        numbering,
      );
      const alternate = atoms.label_alt_id.value(e);
      let isAlternate = !!alternate;
      for (let k = i + 1; isAlternate && k < j; k++)
        isAlternate = atoms.label_alt_id.value(elements[OrderedSet.getAt(indices, k)]) === alternate;
      const size = residueAtomSegments.offsets[residue + 1] - residueAtomSegments.offsets[residue];
      out.push({
        name: `${run.chain} ${nameInWords(atoms.label_comp_id.value(e))} ${run.from}`,
        atoms: j - i,
        isWhole: j - i === size,
        ...(j - i === 1 && size > 1 ? { atom: nameInWords(atoms.label_atom_id.value(e)) } : {}),
        ...(isAlternate && j - i < size ? { alternate: nameInWords(alternate) } : {}),
      });
      i = j;
    }
  }
  return out;
}

function residueText(r: ResidueAt): string {
  const notes = [
    ...(r.atom || r.isWhole ? [] : [many(r.atoms, 'atom')]),
    ...(r.alternate ? [`alternate ${r.alternate}`] : []),
  ];
  return `${r.name}${r.atom ? ` ${r.atom}` : ''}${notes.length ? ` (${notes.join(', ')})` : ''}`;
}

/** Atoms in words: "A TYR 134 OH", "3 residues: A ARG 111, A ARG 132, A TYR 134", "A 1–30 · 30 residues". */
export function atomsInWords(loci: StructureElement.Loci, numbering: Numbering): string {
  if (StructureElement.Loci.isEmpty(loci)) return 'no atoms';
  const few = residuesAt(loci, numbering, Named);
  if (!few) return lociWords(loci, countsOf(loci), numbering);
  const names = few.map(residueText).join(', ');
  return few.length === 1 ? names : `${few.length} residues: ${names}`;
}

/** Which component's name is its own words: one of the kinds everybody has ("Polymer", "Ligand", "Water"). */
const isKind = (params: unknown) => (params as { type?: { name?: string } } | undefined)?.type?.name === 'static';

/** Whether an empty component has atoms where nothing of its structure is hidden (which is taken out of it). */
function isAllHidden(plugin: StructPlugin, ref: Ref): boolean {
  const engine = engineOf(plugin);
  const structure = plugin.models.scene.get(ref)?.parent;
  if (!structure || !hiddenContentsOf(engine.state.data.cells.get(structure)).length) return false;
  const target = componentTargetOf(engine, ref);
  try {
    const of = target && plugin.targets.resolve({ ...target, structures: [structure] }).byStructure.get(structure);
    return !!of && of.bundle.elements.length > 0;
  } catch {
    return false;
  }
}

/** The level a volume is drawn at: " at 1.5 σ", " at 0.32"; '' for what has none. */
export function levelInWords(plugin: StructPlugin, ref: Ref): string {
  const params = engineOf(plugin).state.data.cells.get(ref)?.transform.params as
    | { type?: { params?: { isoValue?: Volume.IsoValue } } }
    | undefined;
  const at = params?.type?.params?.isoValue;
  if (!at) return '';
  const value = at.kind === 'relative' ? at.relativeValue : at.absoluteValue;
  return ` at ${Number(value.toPrecision(4))}${at.kind === 'relative' ? ' σ' : ''}`;
}

/** A component in words; `isEmpty`: there is nothing under it to say. */
export interface ComponentWords {
  readonly text: string;
  readonly isEmpty?: true;
}

/**
 * A component's name, and what it holds where the name does not say it: the name alone for a named kind. `isAsked`: a
 * page asked for it, so one that holds nothing says so; any other is none (`undefined`: a look makes "Ligand" for every
 * structure).
 */
export function componentInWords(
  plugin: StructPlugin,
  ref: Ref,
  label: string,
  isAsked: boolean,
): ComponentWords | undefined {
  const cell = engineOf(plugin).state.data.cells.get(ref);
  const data = cell?.obj?.data;
  const name = nameInWords(label, LongName);
  if (!cell || !(data instanceof Structure)) return { text: name };
  const criteria = isCriteriaName(label);
  if (data.elementCount === 0) {
    // (one that only its criteria name is in the problems, or in the structure's own `hidden: …`)
    if (criteria) return undefined;
    if (isAllHidden(plugin, ref)) return { text: `${name} (hidden)`, isEmpty: true };
    return isAsked ? { text: `${name}: none here`, isEmpty: true } : undefined;
  }
  if (isKind(cell.transform.params)) return { text: name };
  const words = atomsInWords(Structure.toStructureElementLoci(data), plugin.config.targets.numbering);
  return { text: criteria || label === words ? words : `${name} (${words})` };
}

/** What the ends of a measurement are said by, beside their atoms. */
interface Places {
  readonly numbering: Numbering;
  /** Of several structures the one an end is in: " of 1CRN (2)"; '' for one alone. */
  of(structure: Structure): string;
}

function placesOf(plugin: StructPlugin): Places {
  const names = structureNames(plugin);
  return {
    numbering: plugin.config.targets.numbering,
    of(structure) {
      const name = names.size > 1 ? names.get(structureRef(engineOf(plugin), structure) ?? '') : undefined;
      return name === undefined ? '' : ` of ${name}`;
    },
  };
}

const coordinates = (v: ArrayLike<number>) => `[${Array.from(v, (x) => Math.round(x * 100) / 100 + 0).join(', ')}]`;

/** A place in words: one atom by its name, several by their middle (where a measurement of them is taken), a point. */
function pointInWords(point: Exclude<PrimitivePoint, undefined>, places: Places): string {
  if (!StructureElement.Loci.is(point)) return coordinates(point);
  const words = `${atomsInWords(point, places.numbering)}${places.of(point.structure)}`;
  return StructureElement.Loci.size(point) === 1 ? words : `the middle of ${words}`;
}

/**
 * A measurement: its value, then its ends: what is measured at the middle ones first ("angle 98° at …: from … to …"),
 * then what is written there where it is not the value.
 */
function measureInWords(kind: string, value: string, ends: readonly string[], written = ''): string {
  const [a, b, c, d] = ends;
  // (a unit is anybody's words)
  const said = oneLine(value).replace(/\s+/g, ' ').normalize();
  const what = `${kind} ${said}`;
  const other = oneLine(written, LongText).trim();
  // (a minus is written as one or as a hyphen)
  const plain = (text: string) => text.normalize().replace(/\s/g, ' ').replaceAll('\u2212', '-');
  const note = other && plain(other) !== plain(said) ? `; written there: ${quoted(other)}` : '';
  if (kind === 'distance') return `${what}: ${a} to ${b}${note}`;
  if (kind === 'angle') return `${what} at ${b}: from ${a} to ${c}${note}`;
  return `${what} about ${b} to ${c}: from ${a} to ${d}${note}`;
}

/** What a list of drawn things counts them as. */
const Kinds: Readonly<Record<PrimitiveReading['kind'], string>> = {
  distance_measurement: 'distance',
  angle_measurement: 'angle',
  dihedral_measurement: 'dihedral',
  label: 'text',
  tube: 'line',
  arrow: 'arrow',
  ellipse: 'ellipse',
  ellipsoid: 'ellipsoid',
  box: 'box',
  mesh: 'mesh',
  lines: 'set of lines',
};
/** A text longer than this is cut. */
const LongText = 80;

const textInWords = (text: string) => `text ${quoted(oneLine(text, LongText).trim())}`;

function drawnInWords({ kind, value, text, points, count = 0 }: PrimitiveReading, places: Places): string {
  const name = Kinds[kind];
  if (kind === 'mesh') return `mesh of ${many(count, 'triangle')}`;
  if (kind === 'lines') return many(count, 'line');
  const said = kind === 'label' ? textInWords(text ?? '') : name;
  const there = points.filter((p) => p !== undefined);
  if (there.length < points.length)
    return `${said}: not drawn, ${points.length > 1 ? 'an end of it' : 'its place'} has no atoms`;
  const ends = there.map((p) => pointInWords(p, places));
  if (value !== undefined) return measureInWords(name, value, ends, text);
  if (ends.length > 1) return `${said}: ${ends[0]} to ${ends[1]}`;
  // (a text of several atoms, a sphere around them: no middle is measured)
  const [at] = there;
  return `${said} at ${StructureElement.Loci.is(at) ? `${atomsInWords(at, places.numbering)}${places.of(at.structure)}` : ends[0]}`;
}

/** The places said of what a document draws at several. */
const NamedPlaces = 3;

/** Where a node's `instances` draw it: "drawn 2 times: there, moved by [10, 0, 0]"; '' for one drawn where it is said. */
function instancesInWords(instances: readonly Mat4[] | undefined): string {
  if (!instances?.length || (instances.length === 1 && Mat4.isIdentity(instances[0]))) return '';
  const places = instances.slice(0, NamedPlaces).map((m) => {
    if (Mat4.isIdentity(m)) return 'there';
    const by = Mat4.getTranslation(Vec3(), m);
    const angle = radToDeg(Quat.getAxisAngle(Vec3(), Mat4.getRotation(Quat(), m)));
    const turned = Math.round(Math.min(angle, 360 - angle));
    const parts = [
      ...(turned ? [`turned by ${turned}°`] : []),
      ...(Vec3.magnitude(by) > 0.005 ? [`moved by ${coordinates(by)}`] : []),
    ];
    return parts.join(' and ') || 'changed in size or shape';
  });
  const more = instances.length - places.length;
  const all = `${places.join(', ')}${more ? ` and ${more} more` : ''}`;
  return instances.length === 1 ? `; drawn ${all}` : `; drawn ${instances.length} times: ${all}`;
}

/** Something drawn or measured: a line of `describe()`, and what it is counted as where there are many. */
export interface DrawnWords {
  readonly kind: string;
  readonly text: string;
  /** A document's: which shapes of its node draw it. */
  readonly shapes?: readonly PrimitiveShapeKind[];
}

const Primitives = /^mvs\.mvs-(?:inline|download)-primitive-data$/;

/**
 * The document's `primitives` node a shape is of, and which of its shapes it is (its mesh, its lines and its texts are
 * shapes of their own, of one node); `undefined`: the shape is none of a document's.
 */
export function primitivesShape(plugin: StructPlugin, shape: Ref) {
  const { cells } = engineOf(plugin).state.data;
  const provider = cells.get(cells.get(shape)?.transform.parent ?? '');
  const node = cells.get(provider?.transform.parent ?? '');
  // (the shape's own data has the structures its places name by their ref)
  const context = (provider?.obj?.data as { data?: PrimitiveBuilderContext } | undefined)?.data;
  if (!node || !context || !Primitives.test(node.transform.transformer.id)) return undefined;
  const { kind } = provider!.transform.params as { kind: PrimitiveShapeKind };
  return { key: node.transform.ref, kind, context };
}

/** What a document's `primitives` node draws, a line each; `undefined`: it cannot be read. */
export async function primitivesInWords(
  plugin: StructPlugin,
  context: PrimitiveBuilderContext,
): Promise<readonly DrawnWords[] | undefined> {
  // (loaded with the document: here a page that shows none asks for none)
  const { readPrimitives } = await import('@molstar/mvs/components/primitives');
  const places = placesOf(plugin);
  const where = instancesInWords(context.instances);
  try {
    return readPrimitives(context).map((r) => ({
      kind: Kinds[r.kind],
      text: `${drawnInWords(r, places)}${where}`,
      shapes: r.shapes,
    }));
  } catch {
    return undefined;
  }
}

/** The texts a document writes at a structure's components, a line each; `undefined`: the node is no such one. */
export async function labelsInWords(plugin: StructPlugin, ref: Ref): Promise<readonly string[] | undefined> {
  const { cells } = engineOf(plugin).state.data;
  const cell = cells.get(ref);
  const { type } = (cell?.transform.params ?? {}) as { type?: { name: string; params: Partial<CustomLabelProps> } };
  const data = cells.get(cell?.transform.parent ?? '')?.obj?.data;
  if (type?.name !== 'mvs-custom-label' || !(data instanceof Structure)) return undefined;
  const { substructureFromSelector } = await import('@molstar/mvs/components/selector');
  const { numbering } = plugin.config.targets;
  return (type.params.items ?? []).map(({ text, position }) => {
    const said = textInWords(text);
    if (position.name === 'x_y_z')
      return `${said} at ${coordinates([position.params.x, position.params.y, position.params.z])}`;
    const atoms = substructureFromSelector(data, position.params.selector);
    if (!atoms.elementCount) return `${said}: not drawn, its place has no atoms`;
    return `${said} at ${atomsInWords(Structure.toStructureElementLoci(atoms), numbering)}`;
  });
}

/** Whether a representation or a shape is drawn with no opacity at all. */
export function isTransparent(plugin: StructPlugin, ref: Ref): boolean {
  const cell = engineOf(plugin).state.data.cells.get(ref);
  const own = (cell?.transform.params ?? {}) as { alpha?: number; type?: { params?: { alpha?: number } } };
  const values = (cell?.params?.values ?? {}) as { alpha?: number };
  return (own.type?.params?.alpha ?? own.alpha ?? values.alpha) === 0;
}

/** Every measurement of the Measure tools by its node, in the words of a document's. */
export async function measurementsInWords(plugin: StructPlugin): Promise<ReadonlyMap<Ref, DrawnWords>> {
  const r = await plugin.commands.run('measurement.list', {}, { origin: 'host' });
  const out = new Map<Ref, DrawnWords>();
  const places = placesOf(plugin);
  if (r.ok) for (const m of r.value ?? []) out.set(m.ref, { kind: m.kind, text: measurementText(plugin, m, places) });
  return out;
}

function measurementText(plugin: StructPlugin, m: MeasurementInfo, places: Places): string {
  if (m.madeOn) return oneLine(`${m.kind}: measures nothing, ${m.why ?? m.madeOn}`);
  const ends = m.points.map((p) => {
    const at = plugin.targets.resolve(p.target).byStructure.get(p.structure);
    const structure = plugin.models.scene.structureData(p.structure);
    return at && structure ? pointInWords(StructureElement.Bundle.toLoci(at.bundle, structure), places) : p.name;
  });
  const text = m.style.values.customText;
  if (m.value !== undefined) return measureInWords(m.kind, m.value, ends, text);
  if (m.kind === 'label' && text) return `${textInWords(text)} at ${ends[0]}`;
  return ends.length ? `${m.kind} of ${ends.join(', ')}` : m.label;
}
