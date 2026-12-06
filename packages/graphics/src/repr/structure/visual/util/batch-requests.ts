/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { ComputeBatchRun } from '@molstar/graphics/gl/compute/batch';

/**
 * Whether the units' surfaces of a structure of `groups` symmetry groups are batched enough for small units to be
 * faster on the GPU than on the CPU (their surfaces' small-unit cutoffs off): from a few dozen groups the batches'
 * fixed cost is shared (1000 chains of 5 atoms at resolution 1, a frame: the molecular surface 24 ms against 295 on the
 * CPU, the Gaussian 25 against 84); up to 10 k, beyond which what a GPU unit keeps (its visual's state, its arena
 * surface) costs more than the CPU's meshes merged (the NPC, 92 k units of 4 beads at resolution 3: built in 27 s
 * against 14, its first frame 14 s against 1)
 */
export function isBatchedSurfaceScale(groups: number) {
  return groups >= 32 && groups <= 10_000;
}

/** A member's request of a batch and how it settles (`collectBatchRequest`) */
export type BatchRequestEntry<R, O> = {
  readonly request: R;
  settled: boolean;
  resolve: (outcome: O) => void;
  reject: (reason: unknown) => void;
};

/** A run's requests by kind (`collectBatchRequest`'s key), and how many members' are in */
type Collected = { filled: number; kinds: Map<object, { entries: unknown[]; flush: () => void }> };
const CollectedKey = {};

/**
 * The request of a batch's member collected under `key` (its kind) in its run's shared map; once every member's is in
 * (of any kind: a run may hold members of several), each kind's `runAll` gets its requests (in the members' order)
 * through its `queue`. A failure of `runAll` not of one entry's own fails the entries not settled. Returns the
 * member's outcome
 */
export function collectBatchRequest<R, O>(
  run: ComputeBatchRun,
  key: object,
  request: R,
  runAll: (entries: readonly BatchRequestEntry<R, O>[]) => Promise<void>,
  queue: (fn: () => Promise<void>) => Promise<void>,
): Promise<O> {
  let collected = run.shared.get(CollectedKey) as Collected | undefined;
  if (!collected) run.shared.set(CollectedKey, (collected = { filled: 0, kinds: new Map() }));
  let kind = collected.kinds.get(key);
  if (!kind) {
    const entries = new Array<BatchRequestEntry<R, O> | undefined>(run.size);
    const flush = () => {
      const all = entries.filter((e) => e !== undefined) as BatchRequestEntry<R, O>[];
      queue(() => runAll(all)).catch((e) => {
        for (const other of all) if (!other.settled) other.reject(e);
      });
    };
    collected.kinds.set(key, (kind = { entries, flush }));
  }
  const entry: BatchRequestEntry<R, O> = { request, settled: false, resolve: undefined!, reject: undefined! };
  const outcome = new Promise<O>((resolve, reject) => {
    entry.resolve = (o) => {
      entry.settled = true;
      resolve(o);
    };
    entry.reject = (e) => {
      entry.settled = true;
      reject(e);
    };
  });
  kind.entries[run.index] = entry;
  // the last member's request in: each kind's batch queued once, in the members' order
  collected.filled += 1;
  if (collected.filled === run.size) for (const k of collected.kinds.values()) k.flush();
  return outcome;
}

/** Settles `entry` by `run` (its own failure its own) */
export async function settleBatchRequest<R, O>(entry: BatchRequestEntry<R, O>, run: () => Promise<O>) {
  try {
    entry.resolve(await run());
  } catch (e) {
    entry.reject(e);
  }
}
