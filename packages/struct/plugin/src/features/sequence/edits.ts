/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The edits of the bands (plugin › Sequence › Tracks, Edits): what a person changed in Seq*, each structure's own; the
// `sequence-bands` level's. Eager and small: how they are told and applied is the runtime's (`description.ts`).

import type { Op } from '@molstar/core/repr/patch';
import type { Value } from '@molstar/core/repr/tree';

/** One change a person made of a structure's description, as plain data. */
export interface BandEdit {
  readonly op: Op;
  /** What a `set` or `unset` replaced; none: nothing was set. */
  readonly was?: Value;
  /** A placed node's siblings before it, the nearest first: it goes after the first that is there. */
  readonly after?: readonly string[];
  /** The order a move changed. */
  readonly order?: readonly string[];
  /** The chains it names by their place (`u1`), each as its chain and its operator: it is of these only. */
  readonly units?: Readonly<Record<string, string>>;
}
export type BandEdits = readonly BandEdit[];

/** A structure in the scene, with its identity (`identityOf`). */
export interface EditedStructure {
  readonly ref: string;
  readonly of: string;
}

/**
 * The edits kept: each structure's own list, by its ref and identity, and by identity the list changed last, which a
 * structure with none of its own starts from (loaded again, a second copy, a session).
 */
export interface EditsKept {
  readonly own: Readonly<Record<string, BandEdits>>;
  readonly starts: Readonly<Record<string, BandEdits>>;
}

export const NoEdits: BandEdits = [];
export const NoneKept: EditsKept = { own: {}, starts: {} };

/** The identities a start is kept for: past it, the one changed longest ago goes. A structure in the scene keeps its own. */
export const MaxStarts = 64;

export const keyOf = ({ ref, of }: EditedStructure) => `${ref}\0${of}`;

/** A structure's edits: its own, else what it starts from. Asking changes nothing. */
export const editsFor = (kept: EditsKept, s: EditedStructure): BandEdits =>
  kept.own[keyOf(s)] ?? kept.starts[s.of] ?? NoEdits;

/**
 * A structure's edits changed, by a command on its band only. Every other structure in the scene (`scene`) keeps what
 * it has: one that still had its start takes it for its own. `isRef`: whether a ref is still in the tree.
 */
export function changeEdits(
  kept: EditsKept,
  s: EditedStructure,
  edits: BandEdits,
  scene: readonly EditedStructure[],
  isRef: (ref: string) => boolean,
): EditsKept {
  if (edits === editsFor(kept, s) || (!edits.length && !editsFor(kept, s).length)) return kept;
  const own: Record<string, BandEdits> = {};
  for (const k in kept.own) if (isRef(k.slice(0, k.indexOf('\0')))) own[k] = kept.own[k];
  for (const o of scene) if (o.of === s.of || kept.starts[o.of]) own[keyOf(o)] ??= editsFor(kept, o);
  own[keyOf(s)] = edits;
  // the one changed last at the end
  const { [s.of]: _, ...rest } = kept.starts;
  const starts: Record<string, BandEdits> = rest;
  if (edits.length) starts[s.of] = edits;
  const ids = Object.keys(starts);
  for (const id of ids.slice(0, Math.max(0, ids.length - MaxStarts))) delete starts[id];
  return { own, starts };
}

/** The track an op is on, or puts something in: its id under a section. */
const trackOf = (op: Op): string | undefined => {
  const path = 'at' in op ? op.at : 'parent' in op ? op.parent : undefined;
  return path?.[0] === 'views' ? path[3] : undefined;
};

/** Whether what both lists have is in one order in them. */
export function sameOrder(a: readonly string[], b: readonly string[]): boolean {
  const [inA, inB] = [new Set(a), new Set(b)];
  const rest = b.filter((id) => inA.has(id));
  return a.filter((id) => inB.has(id)).every((id, i) => id === rest[i]);
}

/**
 * The edits a band command leaves: what it says is the band's from then on (a track taken from the band, the tracks'
 * order, the letters' colors), whatever is shown.
 */
export function editsLeft(edits: BandEdits, was: BandSays, now: BandSays): BandEdits {
  const gone = new Set(was.tracks.filter((t) => !now.tracks.includes(t)));
  const ordered = !sameOrder(was.tracks, now.tracks);
  const colored = was.colors !== now.colors;
  const left = edits.filter(({ op }) => {
    const track = trackOf(op);
    if (track !== undefined && gone.has(track)) return false;
    if (ordered && op.op === 'move' && op.parent[0] === 'views' && op.parent.length === 3) return false;
    return !(colored && track === 'letters' && (op.op === 'set' || op.op === 'unset') && op.key === 'color');
  });
  return left.length === edits.length ? edits : left;
}
interface BandSays {
  readonly tracks: readonly string[];
  readonly colors?: object;
}
