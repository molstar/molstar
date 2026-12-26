/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StateTransform } from '@molstar/core/state';
import { PluginStateObject as SO } from '@molstar/engine/state/objects';
import { StateTransformer } from '@molstar/core/state';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { stringHash } from '../helpers/utils.js';
import type { CanvasSaid } from './canvas.js';
import { decodeSaid, encodeSaid } from './encoding.js';
import type { Branches } from './params.js';

// What a document said last, in a cell of its own (`load.md §7`): history, sessions and rollbacks carry it with the
// cells it is about. Apart from the loading code: a session's reader needs the transformer alone.

type Ref = StateTransform.Ref;

/** A node of the document, as known from one load to the next (`identity.ts`). */
export interface SaidNode {
  readonly id: string;
  /** Its parent's id; '' under the root. */
  readonly parent: string;
  /** What it is, a hash: equal under one parent are twins. */
  readonly key: string;
  /** Which of its twins. */
  readonly n: number;
  /** Digests: what the node says itself, and with all below it. */
  readonly own: string;
  readonly all: string;
}

/** A transform of the document as it was written. */
export interface SaidCell {
  readonly ref: Ref;
  readonly node: string;
  readonly parent: Ref;
  readonly transformer: string;
  /** The hash of its params. */
  readonly version: string;
  /** Of a picture: a digest of each branch of its params (`params.ts`). */
  readonly branches?: Branches;
  readonly state?: StateTransform.State;
  readonly tags?: readonly string[];
  readonly dependsOn?: readonly Ref[];
}

/** The camera a document named: whether it was applied (`load.md §7`, The camera). */
export interface SaidCamera {
  readonly digest: string;
  readonly due?: 'apply' | 'orientation';
}

export interface DocumentSaid {
  readonly nodes: readonly SaidNode[];
  readonly cells: readonly SaidCell[];
  /** For a session: in one plugin it is kept beside the tree, as history does not restore the camera. */
  readonly camera?: SaidCamera;
}

class Said extends SO.Create<{}>({ name: 'MolViewSpec document', typeClass: 'Object' }) {}

export const MVSDocumentRecord = StateTransformer.builderFactory('mvs')({
  name: 'document-said',
  display: { name: 'MolViewSpec document', description: 'What a document of an app said last' },
  from: SO.Root,
  to: Said,
  params: { said: PD.Value<DocumentSaid | CanvasSaid | undefined>(undefined, { isHidden: true }) },
})({
  apply: () => new Said({}, { label: 'MolViewSpec document' }),
  update: () => StateTransformer.UpdateResult.Updated,
  // (a file's: anything may be in it)
  customSerialization: {
    toJSON: ({ said }) => ({ said: said && encodeSaid(said) }),
    fromJSON: (p) => ({ said: decodeSaid((p as { said?: unknown } | undefined)?.said) }),
  },
});

const Prefix = '!mvs-document:';
/** What every ref of the document `name` begins with: how its cells are known, in an undone and a saved state too. */
export function mvsDocumentPrefix(name: string): string {
  return `${Prefix}${stringHash(name)}:`;
}
/** Whether the ref is of a document of an app. */
export const isMVSDocumentRef = (ref: string): boolean => ref.startsWith(Prefix);
/** The cell of the document's record. */
export const recordRef = (prefix: string): Ref => `${prefix}said`;
/** The one record of what the documents say of the canvas. */
export const CanvasRecordRef: Ref = `${Prefix}canvas`;
/**
 * The canvas's records written in this page. Of one that a file brought nothing is believed (`load.md §7`, The canvas):
 * what was there before a document may name any image.
 */
export const OwnCanvasRecords = new WeakSet<CanvasSaid>();
/** Whether something of it waits for a canvas. */
export const isCanvasDue = (said: CanvasSaid | undefined): boolean =>
  !!said && OwnCanvasRecords.has(said) && Object.values(said.items).some((i) => !i!.said.at(-1)!.wrote);

/** The entries of `next`, each the one of `old` where they say the same: steps of a history share them. */
export function shared<T extends object>(
  old: readonly T[] | undefined,
  next: readonly T[],
  key: (x: T) => string,
): readonly T[] {
  if (!old) return next;
  const known = new Map(old.map((x) => [key(x), x]));
  let same = old.length === next.length;
  const out = next.map((x, i) => {
    const o = known.get(key(x));
    const kept = o && sameEntry(o, x) ? o : x;
    if (kept !== old[i]) same = false;
    return kept;
  });
  return same ? old : out;
}

function sameEntry(a: object, b: object): boolean {
  const x = a as Record<string, unknown>;
  const y = b as Record<string, unknown>;
  for (const k of new Set([...Object.keys(x), ...Object.keys(y)]))
    if (x[k] !== y[k] && (typeof x[k] !== 'object' || JSON.stringify(x[k]) !== JSON.stringify(y[k]))) return false;
  return true;
}
