/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The atoms a measurement was made on (plugin › Measurements, Another entry): the engine keeps them by unit and index,
// which are others as soon as the structure is made of others (its file without some residues, another model or
// assembly, another entry). On the structure it was made on they are used as they are; for another they are kept by name
// (`places.ts`) and found again in what stands there: measured at their new indices, or, any of them missing, nowhere
// (not drawn, read without a value) until all are back.

import type { Observable, ReadonlyState } from '@molstar/core/reactive';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import type { StateObjectCell } from '@molstar/core/state';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { PluginContext } from '@molstar/engine/context';
import { PluginStateObject } from '@molstar/engine/state/objects';
import { MultiStructureSelectionFromBundle } from '@molstar/engine/state/transforms/structure/selection';
import type { EngineDataChange } from '../../engine/bridge.js';
import {
  type EntryFacts,
  entryNameOf,
  factsOf,
  isEntryFacts,
  type StructureTrace,
  traceOf,
  traceOfFacts,
} from '../../selection/identity.js';
import {
  copyOf,
  findPlaces,
  isOfResidues,
  isPlaces,
  type MissingPlace,
  missingWords,
  type Places,
  placesOf,
  sameAtoms,
  stands,
  tracesOf,
  type UnitTrace,
} from '../../selection/places.js';
import type { Ref } from '../../selection/types.js';
import type { Numbering } from '../../selection/words.js';

/** `made-on:<the point's key>:<Saved>`, on the atoms' selection cell: saved with the scene, undone with it. */
const Tag = 'made-on:';

/** What a point was made on: its structure's entry, its atoms by name (none: no atoms, coarse units). */
interface Saved {
  readonly is: EntryFacts;
  /** Its entry as people write it. */
  readonly of: string;
  readonly places?: Places;
}

/** The first of a point's tags that reads; one that does not (an earlier form, cut short) is no tag. */
function savedOf(cell: StateObjectCell, key: string): Saved | undefined {
  const prefix = `${Tag}${key}:`;
  for (const t of cell.transform.tags ?? []) {
    if (!t.startsWith(prefix)) continue;
    try {
      const v = JSON.parse(t.slice(prefix.length)) as Saved | null;
      if (v && isEntryFacts(v.is) && typeof v.of === 'string' && (v.places === undefined || isPlaces(v.places)))
        return v;
    } catch {
      // not JSON
    }
  }
  return undefined;
}

/** What a point was made on. */
interface Made {
  readonly trace: StructureTrace;
  readonly saved: Saved;
  /** Made (not read from a session) on these units, at the bundle's indices: used as they are while those stand. */
  readonly on?: { readonly units: readonly UnitTrace[]; readonly bundle: StructureElement.Bundle };
}

interface PointParams {
  readonly key: string;
  readonly ref: Ref;
  readonly groupId?: string;
  readonly bundle: StructureElement.Bundle;
}
const pointsOf = (cell: StateObjectCell) =>
  (cell.transform.params as { selections: readonly PointParams[] }).selections;
export const isMeasured = (cell: StateObjectCell | undefined): cell is StateObjectCell =>
  cell?.transform.transformer === MultiStructureSelectionFromBundle;
const structureAt = (engine: PluginContext, ref: Ref) =>
  engine.state.data.cells.get(ref)?.obj?.data as Structure | undefined;

/** A point's atoms where they are now. */
export interface MeasuredPoint {
  readonly structureRef: Ref;
  readonly loci: StructureElement.Loci;
}

/** Where a measurement's atoms are: every point's, or why it is measured nowhere. */
type Where =
  | { readonly points: readonly MeasuredPoint[] }
  | { readonly madeOn: string; readonly missing?: MissingPlace | 'unknown' };

interface Known {
  /** By the point's key: what it was made on. */
  readonly made: Map<string, Made>;
  /** The points picked as residues, by key. */
  readonly residues: Set<string>;
  /** The structures `where` was found in. */
  on: readonly (Structure | undefined)[];
  where: Where | undefined;
  /** The bundles were written for `on` once: never again for the same. */
  written: boolean;
  /** Its drawings hidden here, which its eye shows. */
  hidden: boolean;
}
const Measured = new WeakMap<StateObjectCell, Known>();

function knownOf(cell: StateObjectCell): Known {
  let k = Measured.get(cell);
  if (!k)
    Measured.set(
      cell,
      (k = { made: new Map(), residues: new Set(), on: [], where: undefined, written: false, hidden: false }),
    );
  return k;
}

/** The tags that say what each point was made on. */
export function madeOnTags(engine: PluginContext, cell: StateObjectCell): string[] {
  const { made } = knownOf(cell);
  whereIs(engine, cell);
  return [...made].map(([key, { saved }]) => `${Tag}${key}:${JSON.stringify(saved)}`);
}

/** A measurement just made, its points in order: which were picked as residues (the engine's bundles do not say). */
export function pickedAs(cell: StateObjectCell, picks: readonly StructureElement.Loci[]): void {
  const known = knownOf(cell);
  const keys = pointsOf(cell).map((p) => p.key);
  if (keys.length !== picks.length) return;
  picks.forEach((l, i) => {
    if (isOfResidues(l)) known.residues.add(keys[i]);
  });
  if (!known.residues.size) return;
  // named already, as it was drawn: named again
  known.made.clear();
  known.where = undefined;
}

/** A point's atoms by its bundle in `now`; undefined: it names units or indices `now` has not. */
function byBundle(bundle: StructureElement.Bundle, now: Structure): StructureElement.Loci | undefined {
  const loci = StructureElement.Bundle.toLoci(bundle, now);
  let units = 0;
  for (const e of bundle.elements) for (const g of e.groupedUnits) units += g.length;
  if (!units || loci.elements.length !== units) return undefined;
  return loci.elements.every((e) => OrderedSet.max(e.indices) < e.unit.elements.length) ? loci : undefined;
}

function whereIs(engine: PluginContext, cell: StateObjectCell): Where {
  const known = knownOf(cell);
  const params = pointsOf(cell);
  const on = params.map((p) => structureAt(engine, p.ref));
  if (known.where && on.length === known.on.length && on.every((s, i) => s === known.on[i])) return known.where;
  const was = known.where && 'points' in known.where ? known.where.points : undefined;
  known.on = on;
  known.written = false;
  return (known.where = find(cell, params, on, known, was));
}

function find(
  cell: StateObjectCell,
  params: readonly PointParams[],
  on: readonly (Structure | undefined)[],
  { made, residues }: Known,
  was: readonly MeasuredPoint[] | undefined,
): Where {
  const points: MeasuredPoint[] = [];
  // another frame of the same atoms: no name read; one point elsewhere, and all are found again, together
  const still = !!was && was.length === on.length && was.every((p, i) => !!on[i] && sameAtoms(p.loci, on[i]));
  const together = new Map<Structure, { i: number; m: Made; places: Places }[]>();
  for (const [i, { key, ref, bundle }] of params.entries()) {
    const now = on[i];
    if (!now) return { madeOn: '' };
    let m = made.get(key);
    if (!m) {
      const saved = savedOf(cell, key);
      if (saved) m = { saved, trace: traceOfFacts(saved.is) };
      else {
        // made elsewhere: on the structure it is first seen on, where its indices are atoms of it
        const loci = byBundle(bundle, now);
        if (!loci) return { madeOn: entryNameOf(now), missing: 'unknown' };
        const places = placesOf(loci, true, residues.has(key));
        m = {
          trace: traceOf(now),
          saved: { is: factsOf(now), of: entryNameOf(now), ...(places ? { places } : {}) },
          on: { units: tracesOf(loci), bundle },
        };
      }
      made.set(key, m);
    }
    if (!m.trace.is(now)) return { madeOn: m.saved.of };
    if (still) {
      const elements = was[i].loci.elements.map((e) => ({ unit: now.unitMap.get(e.unit.id), indices: e.indices }));
      points.push({ structureRef: ref, loci: StructureElement.Loci(now, elements) });
      continue;
    }
    const { places } = m.saved;
    if (!places) {
      const loci = byBundle(bundle, now);
      if (!loci || bundle.hash !== now.hashCode) return { madeOn: m.saved.of, missing: 'unknown' };
      points.push({ structureRef: ref, loci });
      continue;
    }
    const of = together.get(now) ?? [];
    of.push({ i, m, places });
    together.set(now, of);
    points.push({ structureRef: ref, loci: StructureElement.Loci.none(now) });
  }
  // a structure's points found together: as they were made or by name, one copy for another, for all of them or for none
  for (const [now, list] of together) {
    const made = list.every(({ m }) => m.on && stands(m.on.units, now));
    const found = made
      ? list.map(({ m }) => StructureElement.Bundle.toLoci(m.on!.bundle, now))
      : findTogether(
          list.map((l) => l.places),
          now,
        );
    if (!Array.isArray(found)) return { madeOn: list[0].m.saved.of, missing: found };
    list.forEach(({ i }, j) => {
      points[i] = { structureRef: params[i].ref, loci: found[j] };
    });
  }
  return { points };
}

/** Each point is the same atoms in each of the same copies (one, or every copy of an assembly): any copy says it. */
function sayCopiesAlike(points: readonly Places[]): boolean {
  let copies: string | undefined;
  for (const p of points) {
    const by = new Map<string, unknown[]>();
    for (const { op, i, ...of } of p.at) by.set(op, [...(by.get(op) ?? []), of]);
    if (new Set([...by.values()].map((v) => JSON.stringify(v))).size > 1) return false;
    const names = [...by.keys()].sort().join();
    if (names !== (copies ??= names)) return false;
  }
  return true;
}

/** Each point's atoms, all of them found with the copies told apart as they were made; else the first missing. */
function findTogether(points: readonly Places[], now: Structure): StructureElement.Loci[] | MissingPlace {
  const each = (copy?: string): StructureElement.Loci[] | MissingPlace => {
    const out: StructureElement.Loci[] = [];
    for (const p of points) {
      const { loci, missing } = findPlaces(p, now, { copy });
      if (missing) return missing;
      out.push(loci);
    }
    return out;
  };
  const own = each();
  if (Array.isArray(own) || !sayCopiesAlike(points)) return own;
  const seen = new Set<string>();
  for (const u of now.units) {
    const copy = copyOf(u);
    if (seen.has(copy)) continue;
    seen.add(copy);
    const there = each(copy);
    if (Array.isArray(there)) return there;
  }
  return own;
}

/** A measurement's points at their atoms now; undefined where it is measured nowhere (`madeOnAnother`). */
export function measuredPoints(engine: PluginContext, cell: StateObjectCell): readonly MeasuredPoint[] | undefined {
  const where = whereIs(engine, cell);
  return 'points' in where ? where.points : undefined;
}

/** Why a measurement is measured nowhere now: the entry it was made on, and what of it is not there. */
export function madeOnAnother(
  engine: PluginContext,
  cell: StateObjectCell,
  numbering: Numbering = 'auth',
): { readonly madeOn: string; readonly why: string } | undefined {
  const where = whereIs(engine, cell);
  if ('points' in where) return undefined;
  const { madeOn, missing } = where;
  const why = !missing
    ? `made on ${madeOn}`
    : missing === 'unknown'
      ? 'its atoms are not in the structure'
      : missingWords(missing, numbering);
  return { madeOn, why };
}

/** Whether the engine measures at the atoms found (its bundles stand for them). */
function isWritten(cell: StateObjectCell, points: readonly MeasuredPoint[]): boolean {
  const drawn = cell.obj?.data as readonly MeasuredPoint[] | undefined;
  return (
    drawn?.length === points.length && points.every((p, i) => StructureElement.Loci.areEqual(p.loci, drawn[i].loci))
  );
}

/**
 * Keeps the drawings true: one the engine has at other atoms is hidden as it is made, before a frame shows it; where all
 * its atoms are there, its bundles are written anew (no step of History: an undo brings back what it had, and they are
 * found again), and its eye draws it.
 */
export function followMeasured(
  engine: PluginContext,
  data: ReadonlyState<EngineDataChange>,
  representations: Observable<string>,
): () => void {
  const state = engine.state.data;
  let disposed = false;
  let waiting: Set<Ref> | undefined;
  const write = async () => {
    const refs = waiting!;
    waiting = undefined;
    if (disposed) return;
    const b = state.build();
    for (const ref of refs) {
      const cell = state.cells.get(ref);
      const points = isMeasured(cell) && measuredPoints(engine, cell);
      if (!cell || !points || isWritten(cell, points)) continue;
      knownOf(cell).written = true;
      const params = cell.transform.params as object;
      const selections = pointsOf(cell).map((p, i) => ({
        ...p,
        bundle: StructureElement.Bundle.fromLoci(points[i].loci),
      }));
      const tags = madeOnTags(engine, cell);
      b.to(ref).update({ ...params, selections } as never);
      b.to(ref).tag(tags);
    }
    if (b.editInfo.count) await engine.runTask(state.updateTree(b, { doNotUpdateCurrent: true, doNotLogTiming: true }));
  };
  /** Shown or hidden as it should be; whether that changed. */
  const check = (cell: StateObjectCell, settled: boolean): boolean => {
    const known = knownOf(cell);
    const points = measuredPoints(engine, cell);
    const right = !!points && isWritten(cell, points);
    if (right && !known.hidden) return false;
    if (points && !right && settled && !known.written) {
      if (!waiting) {
        waiting = new Set();
        void engine.pendingWork.track('task', 'measured atoms', Promise.resolve().then(write));
      }
      waiting.add(cell.transform.ref);
    }
    let changed = false;
    for (const child of state.tree.children.get(cell.transform.ref)?.values() ?? []) {
      const { obj, state: eye } = state.cells.get(child)!;
      if (!PluginStateObject.isRepresentation3D(obj)) continue;
      const visible = right && !eye.isHidden;
      if (obj.data.repr.state.visible === visible) continue;
      obj.data.repr.setState({ visible });
      changed = true;
    }
    known.hidden = !right;
    return changed;
  };
  const measuredAt = (ref: Ref): StateObjectCell | undefined => {
    const cell = state.cells.get(ref);
    if (!cell || cell.transform.transformer === MultiStructureSelectionFromBundle) return cell;
    // its drawing alone changed (made again, its eye, its options)
    const parent = state.cells.get(cell.transform.parent);
    return isMeasured(parent) ? parent : undefined;
  };
  const offMade = representations.subscribe((ref) => {
    const cell = measuredAt(ref);
    if (cell && check(cell, false)) engine.canvas3d?.syncVisibility();
  });
  const offData = data.listen(({ changed }) => {
    let shown = false;
    for (const ref of changed) {
      const cell = measuredAt(ref);
      if (cell) shown = check(cell, true) || shown;
    }
    if (shown) engine.canvas3d?.syncVisibility();
  });
  return () => {
    disposed = true;
    offData();
    offMade.unsubscribe();
  };
}
