/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The structure adapter's tables (plugin › Sequence, Link): a structure described to Seq* (its polymer chains as units
// of one complex over their entities' sequences), and the table from Seq*'s units and positions to the engine's units
// and elements, joined once per structure and looked up per message. Positions follow the convention every Seq*
// structure description uses: a unit's position `i` is `label_seq_id` `start + i + 1` of its chain.

import { Interval, OrderedSet, Segmentation, SortedArray } from '@molstar/core/data/int';
import type { Node } from '@molstar/core/repr/tree';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { UnitIndex } from '@molstar/model/model/structure/structure/element/util';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import { Sequence } from '@molstar/model/model/sequence';
import { ModelSecondaryStructure } from '@molstar/model/formats/structure/property/secondary-structure';
import type { SecondaryStructure } from '@molstar/model/model/structure/model/properties/secondary-structure';
import type { ResidueIndex } from '@molstar/model/model/structure/model/indexing';
import { SecondaryStructureType } from '@molstar/model/model/structure/model/types';
import { SecondaryStructureProvider as ComputedSecondaryStructure } from '@molstar/model/props/computed/secondary-structure';
import { createSeqSpec, type Location, location, type StructureFacts } from '@molstar/seq-viewer/headless';
import type { SequenceTrackLayer } from '../../spec.js';
import {
  type BandTrack,
  BandKinds,
  BandTracks,
  bandKinds,
  BuiltInTrackLabels,
  DefaultBand,
  type SequenceBand,
} from './band.js';
import type { SequenceSyncLimits } from './config.js';

type SpecBuilder = ReturnType<typeof createSeqSpec>;
type ComplexBuilder = Parameters<NonNullable<Parameters<SpecBuilder['data']['complex']>[2]>>[0];
type ViewBuilder = Parameters<NonNullable<Parameters<SpecBuilder['views']['view']>[2]>>[0];
type SectionBuilder = ReturnType<ViewBuilder['section']>;

/** The complex a described structure is, in the spec `describeStructure` makes. */
export const DescribedComplex = '/data/structure';
/** The described text view's address: the band's `text` style shows it, `tracks` the first view. */
export const TextView = '/views/text';

const alphabetOf = (s: Sequence): 'protein' | 'dna' | 'rna' =>
  s.kind === Sequence.Kind.DNA ? 'dna' : s.kind === Sequence.Kind.RNA ? 'rna' : 'protein';

const chainOf = (u: Unit.Atomic) => u.model.atomicHierarchy.chains.label_asym_id.value(u.chainIndex[u.elements[0]]);
const authChainOf = (u: Unit.Atomic) => u.model.atomicHierarchy.chains.auth_asym_id.value(u.chainIndex[u.elements[0]]);
const entityOf = (u: Unit.Atomic) => u.model.atomicHierarchy.index.getEntityFromChain(u.chainIndex[u.elements[0]]);

/** The polymer units of a structure: atomic units whose entity is a polymer with a sequence, in the structure's order. */
function polymerUnits(structure: Structure): Unit.Atomic[] {
  const out: Unit.Atomic[] = [];
  for (const u of structure.units) {
    if (!Unit.isAtomic(u) || !u.elements.length) continue;
    const e = entityOf(u);
    if (u.model.entities.data.type.value(e) !== 'polymer' || !u.model.sequence.byEntityKey[e]) continue;
    out.push(u);
  }
  return out;
}

/**
 * The atomic units of what is not a sequence's polymer (ligands, ions, water, branched sugars), in the structure's order:
 * what the band's kinds add to it (plugin › Sequence, Band, Kinds).
 */
function otherUnits(structure: Structure): Unit.Atomic[] {
  const out: Unit.Atomic[] = [];
  for (const u of structure.units) {
    if (!Unit.isAtomic(u) || !u.elements.length) continue;
    const e = entityOf(u);
    if (u.model.entities.data.type.value(e) === 'polymer' && u.model.sequence.byEntityKey[e]) continue;
    out.push(u);
  }
  return out;
}

/** A non-polymer unit's residues as Seq* names them: its component codes in order, and its molecule's class. */
function otherResidues(u: Unit.Atomic): { residues: string[]; class: 'water' | 'branched' | 'ion' | 'ligand' } {
  const codes = u.model.atomicHierarchy.atoms.label_comp_id;
  const residues: string[] = [];
  let single = true;
  const it = Segmentation.transientSegments(u.model.atomicHierarchy.residueAtomSegments, u.elements);
  while (it.hasNext) {
    const seg = it.move();
    residues.push(codes.value(u.elements[seg.start]));
    if (seg.end - seg.start > 1) single = false;
  }
  const type = u.model.entities.data.type.value(entityOf(u));
  return { residues, class: type === 'water' ? 'water' : type === 'branched' ? 'branched' : single ? 'ion' : 'ligand' };
}

/**
 * The copies of one polymer chain (its units under an assembly's operators) the band shows as one block when shown
 * together (plugin › Sequence, Band): its first copy's row standing for every copy, labelled with the count
 * (`A ×60`), naming no operator, so the link joins it to every copy and its hover and selection mark them all. Every
 * chain apart is a row a chain, its copies collapsed as together. Distinct chains of one entity stay blocks of their own.
 */
export const CollapsedCopies = 10;

/**
 * A structure as a SeqViewSpec: each polymer entity a sequence (position `p` its `label_seq_id` `p + 1`, an id the
 * sequence lacks an `X`), each polymer chain a unit of the complex `structure` (its chain, its author chain, its
 * operator when the chain has several copies, its observed runs), and a view of the complex with its letters. Together
 * or apart, a chain of `CollapsedCopies` copies or more is one unit for them all (its first copy's row, its count, no
 * operator: the link joins every copy).
 */
export function describeStructure(
  structure: Structure,
  name: string,
  band: SequenceBand = DefaultBand,
  extra: TrackLayers = NoTracks,
): Node {
  const b = createSeqSpec({ title: name });
  const shown = band.chains === 'all' ? undefined : new Set(band.chains);
  const all = polymerUnits(structure).filter((u) => !shown || shown.has(chainOf(u)));
  // a chain of many copies: its first unit alone, the count said once (plugin › Sequence, Band)
  // an assembly's copies of a chain (one chain under its operators); distinct chains of one entity stay blocks
  const copies = new Map<string, number>();
  for (const u of all) copies.set(chainOf(u), (copies.get(chainOf(u)) ?? 0) + 1);
  const collapsed = new Set<string>();
  const units = all.filter((u) => {
    const c = chainOf(u);
    if (copies.get(c)! < CollapsedCopies) return true;
    if (collapsed.has(c)) return false;
    collapsed.add(c);
    return true;
  });
  const entities = new Map<number, ReturnType<typeof b.data.sequence>>();
  for (const u of units) {
    const e = entityOf(u);
    if (entities.has(e)) continue;
    const seq = u.model.sequence.byEntityKey[e].sequence;
    let max = 0;
    for (let i = 0; i < seq.length; i++) max = Math.max(max, seq.seqId.value(i));
    const letters = new Array<string>(max).fill('X');
    for (let i = 0; i < seq.length; i++) {
      const id = seq.seqId.value(i);
      if (id >= 1) letters[id - 1] = seq.code.value(i) || 'X';
    }
    entities.set(e, b.data.sequence(`e${e}`, { alphabet: alphabetOf(seq), letters: letters.join('') }));
  }
  // the band's kinds (plugin › Sequence, Band, Kinds): its ligands, ions, water and sugars as molecules, each unit one
  // chip over its residues; a unit of a kind not shown left out, and one of a chain not shown: a unit follows the
  // polymer chains of its author chain (as apart sections it), one of an author chain with no polymer (water of no
  // chain) shows while any chain does
  const classes = new Set<string>(bandKinds(band).map((k) => BandKinds[k]));
  const polymerAuth = new Set(shown ? polymerUnits(structure).map(authChainOf) : []);
  const shownAuth = new Set(all.map(authChainOf));
  const chainShown = (u: Unit.Atomic) => {
    if (!shown) return true;
    const auth = authChainOf(u);
    return shownAuth.has(auth) || (!polymerAuth.has(auth) && all.length > 0);
  };
  const listed: { u: Unit.Atomic; m: ReturnType<typeof otherResidues> }[] = [];
  if (classes.size)
    for (const u of otherUnits(structure)) {
      if (!chainShown(u)) continue;
      const m = otherResidues(u);
      if (classes.has(m.class)) listed.push({ u, m });
    }
  // an assembly's copies of a chip's chain collapse as a polymer chain's do: its first copy alone, its count, no
  // operator (the link joins every copy)
  const otherCopies = new Map<string, number>();
  for (const { u } of listed) otherCopies.set(chainOf(u), (otherCopies.get(chainOf(u)) ?? 0) + 1);
  const otherCollapsed = new Set<string>();
  const kept = listed.filter(({ u }) => {
    const c = chainOf(u);
    if (otherCopies.get(c)! < CollapsedCopies) return true;
    if (otherCollapsed.has(c)) return false;
    otherCollapsed.add(c);
    return true;
  });
  const others = kept.map((k) => k.u);
  const otherClasses = kept.map((k) => k.m);
  // a chip named by its component (REA, ZN, HOH) where its residues are one, else by its chain; a component on more
  // than one chip of the band named with its chain too (`ZN · F`), the copies' count after (`REA · B ×60`)
  const componentOf = (m: ReturnType<typeof otherResidues>) =>
    m.residues.every((r) => r === m.residues[0]) ? m.residues[0] : undefined;
  const components = new Map<string, number>();
  for (const m of otherClasses) {
    const c = componentOf(m);
    if (c !== undefined) components.set(c, (components.get(c) ?? 0) + 1);
  }
  const otherLabel = (u: Unit.Atomic, m: ReturnType<typeof otherResidues>) => {
    const chain = chainOf(u);
    const c = componentOf(m);
    const name = c === undefined ? chain : components.get(c)! > 1 ? `${c} · ${chain}` : c;
    return otherCollapsed.has(chain) ? `${name} ×${otherCopies.get(chain)}` : name;
  };
  const molecules = others.map((_, i) =>
    b.data.molecule(`h${i}`, { class: otherClasses[i].class, residues: otherClasses[i].residues }),
  );
  const otherAddresses: ReturnType<ComplexBuilder['unit']>[] = [];
  const addresses: ReturnType<ComplexBuilder['unit']>[] = [];
  const complex = b.data.complex('structure', { name }, (c) => {
    units.forEach((u, i) => {
      const chain = chainOf(u);
      const observed = observedRuns(u);
      const n = collapsed.has(chain) ? copies.get(chain)! : 0;
      addresses[i] = c.unit(`u${i}`, {
        of: entities.get(entityOf(u))!,
        chain,
        auth_chain: authChainOf(u),
        label: n ? `${chain} ×${n}` : chain,
        // a collapsed chain names no operator: the link joins it to every copy (`buildLinkTable`)
        ...(!n && (copies.get(chain) ?? 0) > 1 ? { operator: u.conformation.operator.name } : {}),
        observed: { start: observed.start, end: observed.end },
      });
    });
    others.forEach((u, i) => {
      const chain = chainOf(u);
      otherAddresses[i] = c.unit(`h${i}`, {
        of: molecules[i],
        chain,
        auth_chain: authChainOf(u),
        label: otherLabel(u, otherClasses[i]),
        // a collapsed chip names no operator: the link joins it to every copy (`buildLinkTable`)
        ...(!otherCollapsed.has(chain) && (otherCopies.get(chain) ?? 0) > 1
          ? { operator: u.conformation.operator.name }
          : {}),
      });
    });
  });
  // the secondary structure (made only when its track is shown), computed once a chain's copies (its entity and
  // invariant id: an assembly's copies have one assignment), a node a unit on it, the copies sharing their rows: an
  // element hovered is its unit's (one copy, or every copy a collapsed row stands for), never its molecule's (a node
  // on the molecule is every unit's of it)
  const secondary: ReturnType<typeof b.data.ranges>[] = [];
  if (band.tracks.includes('secondary')) {
    const rowsOf = new Map<string, SecondaryRows | undefined>();
    units.forEach((u, i) => {
      const key = `${entityOf(u)}:${u.invariantId}`;
      if (!rowsOf.has(key)) rowsOf.set(key, secondaryRows(structure, u));
      const rows = rowsOf.get(key);
      if (rows) secondary.push(b.data.ranges(`ss-u${i}`, { target: addresses[i], rows }));
    });
  }
  // the tracks in the band's order, each named as the band's track list names it; the letters colored by the band's
  // scheme (its alphabet's default without one); an extension's track: its layer asked once a description, one that
  // throws left out (EC-123)
  const layers = new Map<string, SequenceTrackLayer | undefined>();
  const layerOf = (t: string) => {
    if (!layers.has(t)) layers.set(t, extra.layer(t));
    return layers.get(t);
  };
  // a track's values nodes, made once a description (both styles' sections name them): an entity the band shows each
  const valueNodes = new Map<string, [number, ReturnType<typeof b.data.values>][]>();
  const valuesOf = (t: string, values: NonNullable<SequenceTrackLayer['values']>) => {
    let nodes = valueNodes.get(t);
    if (!nodes) {
      nodes = [];
      for (const [e, list] of values) {
        const target = entities.get(e);
        if (target) nodes.push([e, b.data.values(`${t}-e${e}`, { target, values: Float32Array.from(list) })]);
      }
      valueNodes.set(t, nodes);
    }
    return nodes;
  };
  const tracks = (s: SectionBuilder, text = false) => {
    for (const t of band.tracks) {
      // the text numbers its lines and each group's end (one numbering, matching the wrap): no ruler's ticks too
      if (text && t === 'ruler') continue;
      if (t in BandTracks) {
        const track = s.track(t, { label: BuiltInTrackLabels[t as BandTrack] });
        if (t === 'secondary') secondary.forEach((data, i) => track.layer(`ss${i}`, { type: 'secondary', data }));
        else {
          const color = t === 'letters' && band.colors ? { color: schemeForm(band.colors) } : {};
          track.layer(t, { type: BandTracks[t as BandTrack], ...color } as never);
        }
        continue;
      }
      const layer = layerOf(t);
      if (!layer) continue;
      const { values, ...params } = layer;
      if (!values) {
        s.track(t).layer(t, params as never);
        continue;
      }
      // its values: a layer a polymer entity shown, over the entity's values node (plugin › Sequence › Tracks)
      const track = s.track(t);
      valuesOf(t, values).forEach(([e, data], i) =>
        track.layer(i ? `${t}-e${e}` : t, { ...params, type: 'values', data } as never),
      );
    }
  };
  const sections = (v: ViewBuilder) => {
    // the complex on one row (plugin › Sequence, Band): a block a chain, named by its chain id (copies of a molecule
    // each their own, never one `×N` block), the ruler over them all
    // the kinds shown after the polymers, in Seq*'s order (`branched`, `ligand`, `ion`, then `water`, which Seq*'s
    // default leaves out): only the shown kinds' units are in the complex
    const shownClasses = others.length ? { classes: ['polymer', 'branched', 'ligand', 'ion', 'water'] as never } : {};
    if (!band.apart) v.section('structure', { of: complex, copies: 'each', ...shownClasses }, tracks);
    // every chain apart: a section each, its chain a block of it so its name is on its ruler's line as together (a
    // section of a unit alone is a strip, unnamed), the chips of its author chain after it; chips of an author chain
    // the band shows no polymer of, a section of their own after the chains
    else {
      const byAuth = new Map<string, number[]>();
      others.forEach((u, i) => {
        const list = byAuth.get(authChainOf(u));
        if (list) list.push(i);
        else byAuth.set(authChainOf(u), [i]);
      });
      const chips = (s: SectionBuilder, list: readonly number[]) => {
        for (const i of list) s.block(`h${i}`, { of: otherAddresses[i] });
      };
      addresses.forEach((a, i) =>
        v.section(`u${i}`, { of: a }, (s) => {
          s.block('chain', { of: a });
          const auth = authChainOf(units[i]);
          const list = byAuth.get(auth);
          if (list) {
            chips(s, list);
            byAuth.delete(auth);
          }
          tracks(s);
        }),
      );
      const rest = [...byAuth.values()].flat().sort((x, y) => x - y);
      if (rest.length)
        v.section('others', {}, (s) => {
          chips(s, rest);
          tracks(s);
        });
    }
  };
  // the band's two styles are two views of one description (plugin › Sequence, Band): tracks, and lines of letters;
  // the style shows one (`TextView`), the view's choice, so a style is never a change of the document. The text view
  // is one section of the complex whatever `apart` says (its lines are a chain each already): one more section, never
  // every chain's again (1,000 chains apart: 1,001 sections, not 2,000)
  b.views.view('main', sections);
  // the text wraps whole groups of 10 (Seq*'s default `group`) across the width, its column centred; its height the
  // host's room (Seq*'s `setFillHeight`: the band's pane), its lines scrolling inside past it
  b.views.view('text', { layout: 'text' }, (v) =>
    v.section('structure', { of: complex, align: 'center' }, (s) => tracks(s, true)),
  );
  return b.build();
}

/** A residue's class from Mol*'s flags: a helix (any), a strand, a turn (a bend too when the file lists it); else coil. */
export function secondaryCategory(
  type: SecondaryStructureType,
  bends: boolean,
): 'helix' | 'strand' | 'turn' | undefined {
  const is = (f: SecondaryStructureType.Flag) => SecondaryStructureType.is(type, f);
  if (is(SecondaryStructureType.Flag.Helix) || is(SecondaryStructureType.Flag.DoubleHelix)) return 'helix';
  if (is(SecondaryStructureType.Flag.Beta)) return 'strand';
  if (is(SecondaryStructureType.Flag.Turn) || (bends && is(SecondaryStructureType.Flag.Bend))) return 'turn';
  return undefined;
}

/**
 * A chain's helices, strands and turns as ranges on its unit's positions (`label_seq_id - 1`), one an element of the
 * assignment the 3D view draws: Mol*'s computed one where the structure has it (a cartoon computed it), else the
 * model's own (mmCIF's `struct_conf`, `struct_sheet_range`). Undefined: no assignment, or no element (all coil).
 */
type SecondaryRows = { readonly start: number[]; readonly end: number[]; readonly category: string[] };

function secondaryRows(structure: Structure, u: Unit.Atomic): SecondaryRows | undefined {
  const own = ModelSecondaryStructure.Provider.get(u.model);
  const computed = ComputedSecondaryStructure.get(structure.root).value?.get(u.invariantId);
  const ss: SecondaryStructure | undefined = computed ?? own;
  if (!ss) return undefined;
  // a file's bends are rows; a computed assignment's are not (DSSP assigns them freely, the cartoon draws none)
  const bends = ss === own;
  const seqIds = u.model.atomicHierarchy.residues.label_seq_id;
  const start: number[] = [];
  const end: number[] = [];
  const category: string[] = [];
  let open: string | undefined;
  let key = -1;
  let last = -2;
  const it = Segmentation.transientSegments(u.model.atomicHierarchy.residueAtomSegments, u.elements);
  while (it.hasNext) {
    const r = it.move().index as ResidueIndex;
    const p = seqIds.value(r) - 1;
    if (p < 0) continue;
    const i = ss.getIndex(r);
    const kind = secondaryCategory(ss.type[i], bends);
    const k = ss.key[i];
    // an element goes on while its class and key do and the residues are consecutive
    if (kind !== open || k !== key || p !== last + 1) {
      if (open !== undefined) end[end.length - 1] = last + 1;
      open = kind;
      key = k;
      if (kind !== undefined) {
        start.push(p);
        end.push(p + 1);
        category.push(kind);
      }
    }
    last = p;
  }
  if (open !== undefined) end[end.length - 1] = last + 1;
  return start.length ? { start, end, category } : undefined;
}

/** The extensions' tracks' layers by id (plugin › Sequence › Tracks): none for one unknown or failed. */
export interface TrackLayers {
  layer(track: string): SequenceTrackLayer | undefined;
}

const NoTracks: TrackLayers = { layer: () => undefined };

/** A Seq* theme form naming a scheme (the language's `scheme` form). */
function schemeForm(colors: NonNullable<SequenceBand['colors']>): Node {
  return { kind: 'scheme', params: { ...(colors.params as Record<string, never>), name: colors.theme } };
}

/** A chain's modeled residues as runs on its sequence's positions (`label_seq_id - 1`), merged where they touch. */
function observedRuns(u: Unit.Atomic): { start: number[]; end: number[] } {
  const seqIds = u.model.atomicHierarchy.residues.label_seq_id;
  const start: number[] = [];
  const end: number[] = [];
  const it = Segmentation.transientSegments(u.model.atomicHierarchy.residueAtomSegments, u.elements);
  while (it.hasNext) {
    const p = seqIds.value(it.move().index) - 1;
    if (p < 0) continue;
    const last = end.length - 1;
    if (last >= 0 && end[last] === p) end[last] = p + 1;
    else if (last < 0 || p > end[last]) {
      start.push(p);
      end.push(p + 1);
    }
  }
  return { start, end };
}

// ---- the link table ----

/** A Seq* unit joined to an engine unit: per position of the Seq* unit, its elements as `[from, to)` of `unit.elements`. */
export interface LinkedUnit {
  readonly address: string;
  /** Where the Seq* unit starts on its sequence: `label_seq_id` is `start + i + 1`. */
  readonly start: number;
  unit: Unit.Atomic;
  readonly from: Int32Array;
  readonly to: Int32Array;
  /** A position's later residues apart from its first run (`[from, to, …]`): never the atoms between them. */
  readonly more: ReadonlyMap<number, readonly number[]>;
  /**
   * A non-polymer unit (Everything): its residues by residue index, the position each is. A polymer's positions are its
   * `label_seq_id`s, which a ligand has none.
   */
  readonly positions?: ReadonlyMap<number, number>;
}

/** One structure's table: built once per structure, its units rebound (never rebuilt) by a frame (F-SEQ-7). */
export interface LinkTable {
  structure: Structure;
  /** By the Seq* unit's address: the engine units it stands for (one, or every copy when it names no operator). */
  readonly byAddress: ReadonlyMap<string, readonly LinkedUnit[]>;
  /** By the engine unit's id. */
  readonly byUnit: ReadonlyMap<number, LinkedUnit>;
  /** Polymer residues of the structure: what the size gate reads (`config.sequence.syncLimits.residues`). */
  readonly residues: number;
}

/** What the tables did: built (a structure's first) and rebound (a frame), for the guards. */
export const LinkTableCounts = { built: 0, rebound: 0 };

/** Joins a complex's units (by `label_asym_id` and, when named, the operator) to the structure's units, once. */
export function buildLinkTable(structure: Structure, facts: StructureFacts): LinkTable {
  LinkTableCounts.built++;
  const byAddress = new Map<string, LinkedUnit[]>();
  const byUnit = new Map<number, LinkedUnit>();
  const units = polymerUnits(structure);
  // a row's copies (one invariant id: the same elements under another operator) share its first copy's join, made once
  const joined = new Map<string, LinkedUnit>();
  for (const f of facts.units) {
    if (f.kind !== 'polymer' || f.chain === undefined || f.length === undefined) continue;
    for (const u of units) {
      if (chainOf(u) !== f.chain || byUnit.has(u.id)) continue;
      if (f.operator !== undefined && u.conformation.operator.name !== f.operator) continue;
      const key = `${f.address}\0${u.invariantId}`;
      const first = joined.get(key);
      const linked = first
        ? { address: f.address, start: f.start, unit: u, from: first.from, to: first.to, more: first.more }
        : joinUnit(u, f.address, f.start, f.length);
      if (!first) joined.set(key, linked);
      byUnit.set(u.id, linked);
      const list = byAddress.get(f.address);
      if (list) list.push(linked);
      else byAddress.set(f.address, [linked]);
    }
  }
  // Everything's units: a molecule's positions are its unit's residues, in order. The structure's non-polymer units
  // listed once, by chain: a structure of thousands of ligands and waters is read once, not per unit of the complex
  const others = new Map<string, Unit.Atomic[]>();
  if (facts.units.some((f) => f.kind !== 'polymer'))
    for (const u of otherUnits(structure)) {
      const list = others.get(chainOf(u));
      if (list) list.push(u);
      else others.set(chainOf(u), [u]);
    }
  for (const f of facts.units) {
    if (f.kind === 'polymer' || f.chain === undefined || f.length === undefined) continue;
    for (const u of others.get(f.chain) ?? []) {
      if (byUnit.has(u.id)) continue;
      if (f.operator !== undefined && u.conformation.operator.name !== f.operator) continue;
      const key = `${f.address}\0${u.invariantId}`;
      const first = joined.get(key);
      const linked = first
        ? {
            address: f.address,
            start: 0,
            unit: u,
            from: first.from,
            to: first.to,
            more: first.more,
            positions: first.positions,
          }
        : joinOther(u, f.address, f.length);
      if (!first) joined.set(key, linked);
      byUnit.set(u.id, linked);
      const list = byAddress.get(f.address);
      if (list) list.push(linked);
      else byAddress.set(f.address, [linked]);
    }
  }
  return { structure, byAddress, byUnit, residues: structure.polymerResidueCount };
}

function joinOther(u: Unit.Atomic, address: string, length: number): LinkedUnit {
  const from = new Int32Array(length).fill(-1);
  const to = new Int32Array(length).fill(-1);
  const positions = new Map<number, number>();
  const it = Segmentation.transientSegments(u.model.atomicHierarchy.residueAtomSegments, u.elements);
  for (let p = 0; it.hasNext && p < length; p++) {
    const seg = it.move();
    from[p] = seg.start;
    to[p] = seg.end;
    positions.set(seg.index, p);
  }
  return { address, start: 0, unit: u, from, to, more: new Map(), positions };
}

function joinUnit(u: Unit.Atomic, address: string, start: number, length: number): LinkedUnit {
  const from = new Int32Array(length).fill(-1);
  const to = new Int32Array(length).fill(-1);
  const more = new Map<number, number[]>();
  const seqIds = u.model.atomicHierarchy.residues.label_seq_id;
  const it = Segmentation.transientSegments(u.model.atomicHierarchy.residueAtomSegments, u.elements);
  while (it.hasNext) {
    const seg = it.move();
    const p = seqIds.value(seg.index) - 1 - start;
    if (p < 0 || p >= length) continue;
    if (from[p] < 0) {
      from[p] = seg.start;
      to[p] = seg.end;
    } else if (seg.start === to[p]) to[p] = seg.end;
    else {
      // the same position again, not next to its first run (out-of-order ids, insertion codes): its own run
      const list = more.get(p);
      if (list) list.push(seg.start, seg.end);
      else more.set(p, [seg.start, seg.end]);
    }
  }
  return { address, start, unit: u, from, to, more };
}

/**
 * A new version of the table's structure (a trajectory's frame): the same units again (by id, with the same hierarchy
 * and elements) rebind the table in place; anything else needs a new table (`false`).
 */
export function rebindLinkTable(table: LinkTable, structure: Structure): boolean {
  if (table.structure === structure) return true;
  const next = new Map<number, Unit.Atomic>();
  for (const l of table.byUnit.values()) {
    const u = structure.unitMap.get(l.unit.id);
    if (
      !u ||
      !Unit.isAtomic(u) ||
      u.model.atomicHierarchy !== l.unit.model.atomicHierarchy ||
      !SortedArray.areEqual(u.elements, l.unit.elements)
    )
      return false;
    next.set(u.id, u);
  }
  for (const l of table.byUnit.values()) l.unit = next.get(l.unit.id)!;
  table.structure = structure;
  LinkTableCounts.rebound++;
  return true;
}

/** A unit's element indices a target's ranges reach: the scratch list reused (one hover's at a time). */
const scratch: number[] = [];
function indicesOf(l: LinkedUnit, ranges: ArrayLike<number>): OrderedSet<UnitIndex> | undefined {
  scratch.length = 0;
  for (let i = 0; i + 1 < ranges.length; i += 2) {
    const lo = Math.max(0, ranges[i]);
    const hi = Math.min(l.from.length, ranges[i + 1]);
    for (let p = lo; p < hi; p++) {
      if (l.from[p] < 0) continue;
      for (let k = l.from[p]; k < l.to[p]; k++) scratch.push(k);
      const more = l.more.get(p);
      if (more) for (let m = 0; m < more.length; m += 2) for (let k = more[m]; k < more[m + 1]; k++) scratch.push(k);
    }
  }
  if (!scratch.length) return undefined;
  const sorted = SortedArray.deduplicate(
    SortedArray.ofUnsortedArray(scratch.slice()),
  ) as unknown as SortedArray<UnitIndex>;
  return OrderedSet.ofSortedArray(sorted);
}

/**
 * Seq*'s target (positions of units) as the engine's elements, or undefined when it reaches none. A row standing for a
 * chain's copies reaches every copy, its indices made once and shared (the copies' join is one). `limits`: the size
 * gate on what reaches the structure, every copy counted (60 copies of 100 positions are 6,000 residues): past it,
 * whole chains (`units`) or nothing (`skip`). Seq*'s own gate counts the band's positions, before the copies.
 */
export function lociOfTarget(
  table: LinkTable,
  target: Location,
  limits?: SequenceSyncLimits,
): StructureElement.Loci | undefined {
  let whole = false;
  if (limits) {
    let residues = 0;
    let runs = 0;
    for (const part of target.parts) {
      const n = table.byAddress.get(part.system)?.length ?? 0;
      for (let i = 0; i + 1 < part.ranges.length; i += 2) {
        residues += (part.ranges[i + 1] - part.ranges[i]) * n;
        runs += n;
      }
    }
    if (residues > limits.maxLength || runs > limits.maxRuns) {
      if (limits.over === 'skip') return undefined;
      whole = true;
    }
  }
  // a unit is on one address (`byUnit`): no part reaches it twice
  const elements: { unit: Unit; indices: OrderedSet<UnitIndex> }[] = [];
  for (const part of target.parts) {
    const linked = table.byAddress.get(part.system);
    if (!linked) continue;
    let from: Int32Array | undefined;
    let indices: OrderedSet<UnitIndex> | undefined;
    for (const l of linked) {
      if (whole) {
        elements.push({
          unit: l.unit,
          indices: Interval.ofLength(l.unit.elements.length as UnitIndex) as OrderedSet<UnitIndex>,
        });
        continue;
      }
      if (l.from !== from) {
        from = l.from;
        indices = indicesOf(l, part.ranges);
      }
      if (indices) elements.push({ unit: l.unit, indices });
    }
  }
  return elements.length ? StructureElement.Loci(table.structure, elements) : undefined;
}

/** The engine's elements as Seq*'s target (whole residues on the units they are in), or null when on none. */
export function targetOfLoci(table: LinkTable, loci: StructureElement.Loci): Location | null {
  const parts: { system: string; ranges: number[] }[] = [];
  for (const e of loci.elements) {
    const l = table.byUnit.get(e.unit.id);
    if (!l) continue;
    const seqIds = l.unit.model.atomicHierarchy.residues.label_seq_id;
    const residueOf = l.unit.residueIndex;
    const ranges: number[] = [];
    let lastResidue = -1;
    const n = OrderedSet.size(e.indices);
    for (let i = 0; i < n; i++) {
      const r = residueOf[l.unit.elements[OrderedSet.getAt(e.indices, i)]];
      if (r === lastResidue) continue;
      lastResidue = r;
      const p = l.positions ? (l.positions.get(r) ?? -1) : seqIds.value(r) - 1 - l.start;
      if (p < 0 || p >= l.from.length) continue;
      // in order, a run grows; out of order (ids not ascending), its own range: the Location sorts and merges them
      const last = ranges.length - 1;
      if (last > 0 && ranges[last] === p) ranges[last] = p + 1;
      else if (last < 0 || p < ranges[last - 1] || p > ranges[last]) ranges.push(p, p + 1);
    }
    if (ranges.length) parts.push({ system: l.address, ranges });
  }
  return parts.length
    ? location({ parts: parts.map((p) => ({ system: p.system, ranges: Int32Array.from(p.ranges) })) })
    : null;
}
