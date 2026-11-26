/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { fixtureAssets, manualClock } from '@molstar/struct-plugin/testing';
import { VolumeMock } from '../src/_stories/mocks/Volume/volume-model.js';
import { createRealPlugin, type RealPlugin } from '../src/_stories/support/real-plugin.js';

// The twin of the Volume mock's real stories: the same composition, the model alone (it is DOM-free), its map loaded by
// `data.load-volume` from the committed fixture.

/** Waits on the model's own state (it follows the plugin once each command and its read are done), never a sleep. */
async function until(done: () => boolean) {
  for (let i = 0; i < 200 && !done(); i++) {
    await real.plugin.settle();
    await Promise.resolve();
  }
}

let real: RealPlugin;
let m: VolumeMock;
beforeAll(async () => {
  real = await createRealPlugin({ assets: fixtureAssets('volume-blob.ccp4'), clock: manualClock() });
  m = new VolumeMock({ real, reprs: [{ sigma: 1.5 }, { sigma: 3 }] });
  await m.ready;
});
afterAll(async () => {
  m?.dispose();
  await real?.dispose();
});

describe('the Volume mock on the real plugin', () => {
  it('lists the map the plugin loaded, with its statistics and its two levels', () => {
    const [v] = m.volumes.value;
    expect(v.label).toBe('volume-blob.ccp4');
    expect(v.stats).toEqual(real.plugin.models.volumes.value[0].stats);
    expect(v.stats.max).toBeCloseTo(1, 5);
    expect(v.histogram.counts.length).toBeGreaterThan(1);
    const levels = m.reprs.value.map((r) => (r.value - v.stats.mean) / v.stats.sigma);
    expect(levels[0]).toBeCloseTo(1.5, 3);
    expect(levels[1]).toBeCloseTo(3, 3);
    expect(real.surface.runs.value.some((r) => r.id === 'data.load-volume' && r.ok)).toBe(true);
  });

  it('runs a level as volume.set-isovalue of the plugin and follows it', async () => {
    const r = m.reprs.value[0];
    const level = r.value;
    const before = real.surface.runs.value.length;
    m.run('volume.set-isovalue', { representation: r.id, value: 0.5 });
    await real.plugin.settle();
    const run = real.surface.runs.value.slice(before).find((x) => x.id === 'volume.set-isovalue');
    expect(run?.ok).toBe(true);
    expect(run?.args).toEqual({ ref: r.id, value: 0.5, unit: 'absolute' });
    expect(m.reprs.value[0].value).toBeCloseTo(0.5, 5);
    // The tests share one plugin and run in any order: put the level back for the others.
    m.run('volume.set-isovalue', { representation: r.id, value: level });
    await until(() => Math.abs(m.reprs.value[0].value - level) < 1e-6);
  });

  it('adds and removes a representation through the plugin', async () => {
    const n = m.reprs.value.length;
    m.run('volume.set-representation', { volume: m.volumes.value[0].id, type: 'slice' });
    await until(() => m.reprs.value.length === n + 1);
    expect(m.reprs.value).toHaveLength(n + 1);
    const added = m.reprs.value[n];
    expect(added.type).toBe('slice');
    m.run('volume.remove', { node: added.id });
    await until(() => m.reprs.value.length === n);
    expect(m.reprs.value).toHaveLength(n);
  });
});
