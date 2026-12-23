/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Scheduler } from '@molstar/core/task';
import { now } from '@molstar/core/util/now';
import type { ComputeContext } from '@molstar/graphics/gl/compute';
import { type ComputeBatchScope, openComputeBatch } from '@molstar/graphics/gl/compute/batch';

/**
 * `turnMs`: how long a list's update runs before it lets the event loop go on (frames, input), but for one target's
 * work; `retiredMs`: how long what an update replaced is kept after it where nothing tells it draws the list
 * (`createRetired`). Tests set them
 */
export const TargetBatchTimes = { turnMs: 30, retiredMs: 500 };

/**
 * A list's targets made together while it is updated: the ones started in a turn (`TargetBatchTimes`, `size` at most)
 * in one batch of `compute` (`openComputeBatch`: their GPU work recorded together, not a submission and a readback
 * each), what each does once it is done a turn's share too (`turn`). Between turns the event loop goes on, also between
 * targets made without a batch (`step`: spheres); not where no target makes its geometry (other poses, colors): no frame
 * is drawn of a part of the list. `compute` none: no batch to open
 */
export function createTargetBatches(compute: ComputeContext | undefined, size: number) {
  let scope: ComputeBatchScope | undefined;
  let started: { made: Promise<void>; finish: () => void }[] = [];
  let since = now();
  let last = Promise.resolve();
  /** whether a target started since the last `flush` made its geometry: else all is done without the event loop */
  let turns = false;

  async function yieldIfDue() {
    if (now() - since < TargetBatchTimes.turnMs) return;
    await Scheduler.immediatePromise();
    since = now();
  }

  async function settle() {
    scope?.close();
    scope = undefined;
    const list = started;
    started = [];
    const results = await Promise.allSettled(list.map((s) => s.made));
    return { list, results };
  }

  return {
    /**
     * Awaited by a target before work on the main thread that follows its GPU work: one after another, what each does
     * till it awaits again done before the next, the event loop let go on between two once due
     */
    turn() {
      turns = true;
      last = last.then(yieldIfDue);
      return last;
    },
    /**
     * `make` started in the open batch, `finish` called once it is made, in the order started (`flush`). Nothing else
     * is to be awaited before the `flush`: what joined the batch waits for it
     */
    async add(make: () => Promise<void>, finish: () => void) {
      if (compute) scope ??= openComputeBatch(compute);
      started.push({ made: make(), finish });
      if (started.length >= size || now() - since >= TargetBatchTimes.turnMs) await this.flush();
    },
    /** Awaited after a target made anew outside a batch (its object another: the one before drawn until all are made) */
    step: yieldIfDue,
    /** The targets started made and finished; a failure of one thrown once all are settled */
    async flush() {
      if (started.length === 0) return;
      const { list, results } = await settle();
      for (let i = 0; i < list.length; ++i) {
        const result = results[i];
        if (result.status === 'rejected') throw result.reason;
        list[i].finish();
      }
      if (turns) await yieldIfDue();
      turns = false;
    },
    /** After a failure: the open batch closed, what was started settled, not finished */
    async dispose() {
      if (scope || started.length > 0) await settle();
    },
  };
}

/**
 * What an update replaced (geometries, a store's object), returned (`destroy`) once what draws the list has drawn its
 * new objects instead (`taken`), not while the update runs nor as it ends: frames between draw it still, and its ranges
 * of an arena would be another's. In turns too: thousands are a block of a few tenths of a second
 */
export function createRetired<T>(destroy: (retired: T) => void) {
  let replaced: T[] = [];
  /** what the updates done replaced, by their number: drawn till `taken` */
  let done: { readonly update: number; readonly list: readonly T[] }[] = [];
  let updates = 0;
  let due: T[] = [];
  let drawn = false;
  let disposed = false;
  let turnTimer: ReturnType<typeof setTimeout> | undefined;
  let undrawnTimer: ReturnType<typeof setTimeout> | undefined;

  function turn() {
    turnTimer = undefined;
    const since = now();
    // one a turn at least
    do destroy(due.pop()!);
    while (due.length > 0 && now() - since < TargetBatchTimes.turnMs);
    if (due.length > 0) turnTimer = setTimeout(turn, 0);
  }
  function returnTo(update: number) {
    for (const d of done) if (d.update <= update) for (const r of d.list) due.push(r);
    done = done.filter((d) => d.update > update);
    if (due.length > 0) turnTimer ??= setTimeout(turn, 0);
  }
  /** nothing tells that it draws the list: returned a while after */
  function returnLater() {
    if (drawn || disposed || done.length === 0) return;
    undrawnTimer ??= setTimeout(() => {
      undrawnTimer = undefined;
      if (!drawn) returnTo(updates);
    }, TargetBatchTimes.retiredMs);
  }

  return {
    add(retired: T) {
      if (disposed) destroy(retired);
      else replaced.push(retired);
    },
    /** The update done, the list's objects its new ones */
    release() {
      if (replaced.length === 0) return;
      done.push({ update: ++updates, list: replaced });
      replaced = [];
      returnLater();
    },
    /** The list's objects taken by what draws them; called back once they are drawn in place of those before */
    taken() {
      const update = updates;
      return done.length > 0 ? () => returnTo(update) : undefined;
    },
    /** Whether something draws the list and tells by `taken` */
    setDrawn(value: boolean) {
      drawn = value;
      returnLater();
    },
    /** All returned at once: nothing is drawn any more */
    dispose() {
      disposed = true;
      if (turnTimer !== undefined) clearTimeout(turnTimer);
      if (undrawnTimer !== undefined) clearTimeout(undrawnTimer);
      const all = [...due, ...done.flatMap((d) => d.list), ...replaced];
      due = [];
      done = [];
      replaced = [];
      for (const retired of all) destroy(retired);
    },
  };
}

export type TargetBatches = ReturnType<typeof createTargetBatches>;
