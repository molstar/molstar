/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { fixtureAssets, manualClock } from '@molstar/struct-plugin/testing';
import { FakeStructPlugin } from '../src/_stories/support/fake-plugin.js';
import {
  FakePluginGaps,
  FixtureNames,
  fixtureLocation,
  createRealPlugin,
  type RealPlugin,
} from '../src/_stories/support/real-plugin.js';

// The headless twin of `Viewer/Design/Real plugin`: the same composition (`createRealPlugin`), its ports the tests' (the
// fixture assets over the repository's files, a manual clock, no stage). One plugin for the file.

let real: RealPlugin;
beforeAll(async () => {
  real = await createRealPlugin({ assets: fixtureAssets(...FixtureNames), clock: manualClock() });
});
afterAll(async () => {
  await real?.dispose();
});

describe('the real plugin of the stories', () => {
  it('loads each fixture, read through the policy', async () => {
    for (const name of FixtureNames) {
      const before = real.plugin.models.scene.roots.value.length;
      const r = await real.loadFixture(name);
      expect(r, name).toEqual({ ok: true });
      await real.plugin.settle();
      expect(real.plugin.models.scene.roots.value.length, name).toBeGreaterThan(before);
    }
    const runs = real.surface.runs.value.filter((r) => r.id === 'data.load-url');
    expect(runs.map((r) => (r.args as { url: string }).url)).toEqual(FixtureNames.map(fixtureLocation));
    expect(runs.every((r) => r.ok && r.origin === 'host')).toBe(true);
  });

  it('refuses what is not a fixture or a listed host: the network is never reached', async () => {
    const r = await real.plugin.api.data.loadUrl({ url: 'https://www.ebi.ac.uk/pdbe/entry-files/download/1cbs.bcif' });
    expect(r.ok).toBe(false);
    const fixture = await real.plugin.api.data.loadUrl({ url: 'fixture:missing.cif' });
    expect(fixture.ok).toBe(false);
  });

  it('runs a command by id through the surface, and says whether one exists', async () => {
    expect(real.surface.commands.has('data.load-url')).toBe(true);
    expect(real.surface.commands.has('no.such-command')).toBe(false);
    const r = await real.surface.commands.run('no.such-command', {});
    expect(r.ok).toBe(false);
  });
});

describe("the fake plugin's gaps", () => {
  it("lists the fake plugin's commands the real one does not have", () => {
    const fake = new FakeStructPlugin();
    const ids = [
      'scene.set-visibility',
      'scene.pick',
      'representation.update',
      'representation.set',
      'representation.color-by',
      'selection.set',
      'selection.clear',
      'selection.previous',
      'focus.set',
      'hover.set',
    ];
    for (const id of ids) expect(fake.commands.has(id), `the fake has ${id}`).toBe(true);
    const missing = ids.filter((id) => !real.surface.commands.has(id));
    // `scene.pick` is the default UI's view state, not a command; the other nine exist with other arguments (the gap list).
    expect(missing).toEqual(['scene.pick']);
  });

  it("names each member of the fake plugin's surface once", () => {
    const members = FakePluginGaps.map((g) => g.member);
    expect(new Set(members).size).toBe(members.length);
    for (const m of ['commands.run', 'models.scene', 'models.selection (+ history)', 'models.picked', 'models.runs']) {
      expect(members).toContain(m);
    }
  });
});
