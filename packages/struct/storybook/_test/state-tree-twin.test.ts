/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { fixtureAssets, manualClock } from '@molstar/struct-plugin/testing';
import { StateTreeCtx } from '../src/_stories/mocks/StateTree/model.js';
import { createRealPlugin, type RealPlugin } from '../src/_stories/support/real-plugin.js';

// The twin of the State tree mock's real stories: the model alone (DOM-free) over the plugin's tree, 1CBS from the
// fixtures.

let real: RealPlugin;
let ctx: StateTreeCtx;
beforeAll(async () => {
  real = await createRealPlugin({ assets: fixtureAssets('1cbs_full.bcif'), clock: manualClock() });
  await real.loadFixture('1cbs_full.bcif');
  await real.plugin.settle();
  ctx = new StateTreeCtx([], { real });
});
afterAll(async () => {
  ctx?.dispose();
  await real?.dispose();
});

const settled = async () => {
  await real.plugin.settle();
  await new Promise((r) => setTimeout(r, 50));
};

describe('the State tree mock on the real plugin', () => {
  it("shows the plugin's tree and reads a cell's params when it is picked", async () => {
    const download = real.plugin.models.stateTree.nodes.find((n) => n.transformer === 'ms-plugin.download')!;
    expect(ctx.cells.value.map((c) => c.ref)).toEqual(real.plugin.models.stateTree.nodes.map((n) => n.ref));
    await ctx.pick(download.ref);
    expect(ctx.picked.value).toBe(download.ref);
    expect(Object.keys(ctx.cell(download.ref).value!.params)).toContain('url');
  });

  it("runs the eye as state.set-visibility and Undo as history.undo, labelled by the plugin's history", async () => {
    const cart = real.plugin.models.stateTree.nodes.find((n) => n.kind === 'representation')!;
    ctx.run('state.set-visibility', { node: cart.ref, visible: false });
    await settled();
    expect(ctx.cell(cart.ref).value!.hidden).toBe(true);
    expect(ctx.undoLabel.value).toBeTruthy();
    ctx.run('history.undo');
    await settled();
    expect(ctx.cell(cart.ref).value!.hidden).toBe(false);
    expect(real.surface.runs.value.some((r) => r.id === 'state.set-visibility' && r.ok)).toBe(true);
  });

  it('refuses an update the plugin puts back, with no step and a message on the status line', async () => {
    const download = real.plugin.models.stateTree.nodes.find((n) => n.transformer === 'ms-plugin.download')!;
    await ctx.pick(download.ref);
    const before = real.plugin.models.history.steps.value.length;
    ctx.run('state.update', { node: download.ref, params: { url: 'not a url' } });
    await settled();
    expect(real.surface.runs.value.at(-1)).toMatchObject({ id: 'state.update', ok: false });
    expect(real.plugin.models.history.steps.value.length).toBe(before);
  });
});
