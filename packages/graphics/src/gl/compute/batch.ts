/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { ComputeContext } from '../compute.js';

/**
 * A member of a batch (`joinComputeBatch`): it calls `wait` once before its batched work (resolved when the batch
 * runs: every member waiting or gone, the scope closed), or `leave` where it has none (failed or not batched); one of
 * them once
 */
export interface ComputeBatchTicket {
  wait(): Promise<ComputeBatchRun>;
  leave(): void;
}

/**
 * The batch a member waited for, as it runs: its waiting members `size`, this one's place among them `index` (in the
 * order they joined), and what they share (`shared`: e.g. their work collected, run once all of it is)
 */
export interface ComputeBatchRun {
  readonly index: number;
  readonly size: number;
  readonly shared: Map<unknown, unknown>;
}

/** A batch's scope (`openComputeBatch`): closed once its members are started (synchronously or not) */
export interface ComputeBatchScope {
  close(): void;
}

class ComputeBatch {
  private members = 0;
  private gone = 0;
  private closed = false;
  private ran = false;
  /** the waiting members' resolutions, in the order they joined (their work then queued in that order) */
  private readonly waiting: { order: number; resolve: (run: ComputeBatchRun) => void }[] = [];

  join(): ComputeBatchTicket {
    const order = this.members++;
    let done = false;
    const once = () => {
      if (done) throw new Error('a compute batch member waits or leaves once');
      done = true;
    };
    return {
      wait: () => {
        once();
        return new Promise<ComputeBatchRun>((resolve) => {
          this.waiting.push({ order, resolve });
          this.check();
        });
      },
      leave: () => {
        once();
        this.gone += 1;
        this.check();
      },
    };
  }

  close() {
    this.closed = true;
    this.check();
  }

  private check() {
    if (this.ran || !this.closed || this.waiting.length + this.gone < this.members) return;
    this.ran = true;
    this.waiting.sort((a, b) => a.order - b.order);
    const size = this.waiting.length;
    const shared = new Map<unknown, unknown>();
    for (let index = 0; index < size; ++index) this.waiting[index].resolve({ index, size, shared });
    this.waiting.length = 0;
  }
}

/**
 * The units a caller's window holds (a merged visual's segments, a representation's visuals): their work one batch, the
 * next window's started once it is made
 */
export const ComputeBatchWindow = 1024;

const open = new WeakMap<ComputeContext, ComputeBatch>();

/**
 * Opens a batch on `compute`: the work that joins it (`joinComputeBatch`) while it is open waits until each member
 * waits or left and the scope is closed, then runs in the order the members joined. One open at a time: a scope opened
 * inside another closes into the outer one (its members the outer's)
 */
export function openComputeBatch(compute: ComputeContext): ComputeBatchScope {
  if (open.has(compute)) return { close: () => {} };
  const batch = new ComputeBatch();
  open.set(compute, batch);
  return {
    close: () => {
      if (open.get(compute) === batch) open.delete(compute);
      batch.close();
    },
  };
}

/** The open batch's ticket on `compute`, joined synchronously by work it batches; none outside a scope (alone) */
export function joinComputeBatch(compute: ComputeContext): ComputeBatchTicket | undefined {
  return open.get(compute)?.join();
}
