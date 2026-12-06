/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import type { ComputeContext } from '../../compute.js';
import { joinComputeBatch, openComputeBatch } from '../batch.js';

const context = () => ({}) as ComputeContext;
/** the pending resolutions run (microtasks, no clock) */
const tick = async () => {
  for (let i = 0; i < 4; ++i) await Promise.resolve();
};

describe('compute batch', () => {
  it('has no member outside a scope', () => {
    expect(joinComputeBatch(context())).toBeUndefined();
  });

  it('runs once every member waits or left and the scope is closed, in the order they joined', async () => {
    const compute = context();
    const scope = openComputeBatch(compute);
    const tickets = [0, 1, 2, 3].map(() => joinComputeBatch(compute)!);
    const ran: number[] = [];
    // waiting in another order than they joined
    for (const i of [2, 0, 3]) void tickets[i].wait().then(() => ran.push(i));
    scope.close();
    await tick();
    expect(ran).toEqual([]);
    tickets[1].leave();
    await tick();
    expect(ran).toEqual([0, 2, 3]);
  });

  it('tells each waiting member its place and the size of its batch, and what they share', async () => {
    const compute = context();
    const scope = openComputeBatch(compute);
    const tickets = [0, 1, 2].map(() => joinComputeBatch(compute)!);
    tickets[1].leave();
    const runs = Promise.all([tickets[2].wait(), tickets[0].wait()]);
    scope.close();
    const [last, first] = await runs;
    expect([first.index, first.size, last.index, last.size]).toEqual([0, 2, 1, 2]);
    expect(first.shared).toBe(last.shared);
  });

  it('waits for the scope to close', async () => {
    const compute = context();
    const scope = openComputeBatch(compute);
    const ticket = joinComputeBatch(compute)!;
    let ran = false;
    void ticket.wait().then(() => (ran = true));
    await tick();
    expect(ran).toBe(false);
    scope.close();
    await tick();
    expect(ran).toBe(true);
    // closed: a new member alone
    expect(joinComputeBatch(compute)).toBeUndefined();
  });

  it('runs at once where all members left', async () => {
    const compute = context();
    const scope = openComputeBatch(compute);
    joinComputeBatch(compute)!.leave();
    scope.close();
    const next = openComputeBatch(compute);
    const ticket = joinComputeBatch(compute)!;
    next.close();
    await expect(ticket.wait()).resolves.toMatchObject({ index: 0, size: 1 });
  });

  it('takes a scope opened inside another as the outer one', async () => {
    const compute = context();
    const outer = openComputeBatch(compute);
    const inner = openComputeBatch(compute);
    const ticket = joinComputeBatch(compute)!;
    let ran = false;
    void ticket.wait().then(() => (ran = true));
    inner.close();
    await tick();
    expect(ran).toBe(false);
    outer.close();
    await tick();
    expect(ran).toBe(true);
  });

  it('throws where a member waits or leaves twice', () => {
    const compute = context();
    const scope = openComputeBatch(compute);
    const ticket = joinComputeBatch(compute)!;
    ticket.leave();
    expect(() => ticket.leave()).toThrow();
    scope.close();
  });
});
