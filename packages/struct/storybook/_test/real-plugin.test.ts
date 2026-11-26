/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { Asset } from '@molstar/core/util/assets';
import type { ReadOrigin } from '@molstar/struct-plugin/security/codes';
import { judgeRead } from '@molstar/struct-plugin/security/policy';
import { fixtureAssets, manualClock } from '@molstar/struct-plugin/testing';
import { FakeStructPlugin } from '../src/_stories/support/fake-plugin.js';
import {
  FakePluginGaps,
  FixtureNames,
  ServedFixtureAssets,
  fixtureLocation,
  createRealPlugin,
  followLink,
  storyPolicyDefaults,
  storySettle,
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
    // only this test's runs: the others may run first (shuffled)
    const start = real.surface.runs.value.length;
    for (const name of FixtureNames) {
      const before = real.plugin.models.scene.roots.value.length;
      const r = await real.loadFixture(name);
      expect(r, name).toEqual({ ok: true });
      await real.plugin.settle();
      expect(real.plugin.models.scene.roots.value.length, name).toBeGreaterThan(before);
    }
    const runs = real.surface.runs.value.slice(start).filter((r) => r.id === 'data.load-url');
    expect(runs.map((r) => (r.args as { url: string }).url)).toEqual(FixtureNames.map(fixtureLocation));
    expect(runs.every((r) => r.ok && r.origin === 'host')).toBe(true);
  });

  it("the story's settle (the layout check's wait) waits for a load it did not start, then reports quiet", async () => {
    vi.stubGlobal('requestAnimationFrame', (f: () => void) => setTimeout(f, 0));
    expect((globalThis as { __molstarStorySettle?: unknown }).__molstarStorySettle).toBe(storySettle);
    // a plugin of its own: the file's shares its fixtures with the other tests (shuffled)
    const own = await createRealPlugin({ assets: fixtureAssets(...FixtureNames), clock: manualClock() });
    try {
      const load = own.loadFixture(FixtureNames[0]);
      expect(await storySettle()).toBe(true);
      // the load ran to its end within the settle
      expect(own.surface.runs.value.map((r) => r.id)).toContain('data.load-url');
      expect(own.plugin.models.scene.roots.value.length).toBe(1);
      expect(await load).toEqual({ ok: true });
    } finally {
      await own.dispose();
    }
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

describe("a step's links", () => {
  /** Two steps over the 1CBS fixture, keyed `a` and `b`. */
  const story = () => {
    const root = {
      kind: 'root',
      children: [
        {
          kind: 'download',
          params: { url: fixtureLocation('1cbs_full.bcif') },
          children: [
            { kind: 'parse', params: { format: 'bcif' }, children: [{ kind: 'structure', params: { type: 'model' } }] },
          ],
        },
      ],
    };
    return JSON.stringify({
      kind: 'multiple',
      metadata: { version: '1', timestamp: '2026-01-01T00:00:00Z' },
      snapshots: ['a', 'b'].map((key) => ({ root, metadata: { key, title: key } })),
    });
  };

  it('runs `#key` and a command link `!…` as origin `link`; an unsafe command is blocked, nothing run', async () => {
    // a plugin of its own: the story's steps would stay in the file's shared one
    const real = await createRealPlugin({ assets: fixtureAssets(...FixtureNames), clock: manualClock() });
    try {
      const r = await real.plugin.api.data.loadMvs({ data: story() }, { origin: 'host' });
      expect(r.ok, r.message).toBe(true);
      const snaps = real.plugin.models.snapshots;
      expect(snaps.current.value).toBe('a');
      expect(await followLink(real.plugin, '!next-snapshot=1')).toEqual({ kind: 'command', ran: ['snapshot.next'] });
      expect(snaps.current.value).toBe('b');
      expect(real.surface.runs.value.at(-1)).toMatchObject({ id: 'snapshot.next', origin: 'link' });
      expect(await followLink(real.plugin, '#a')).toEqual({ kind: 'step', ran: ['snapshot.apply'] });
      expect(snaps.current.value).toBe('a');
      const start = real.surface.runs.value.length;
      expect(await followLink(real.plugin, '!cmd=data.clear')).toMatchObject({ kind: 'blocked' });
      expect(real.surface.runs.value.length).toBe(start);
      expect(await followLink(real.plugin, 'https://www.rcsb.org')).toEqual({ kind: 'web' });
      expect(real.surface.runs.value.at(-1)).toMatchObject({ id: 'snapshot.apply', origin: 'link' });
    } finally {
      await real.dispose();
    }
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
    // all ten exist, with other arguments (the gap list): the fake's `scene.pick { node }` is the picked row
    expect(missing).toEqual([]);
  });

  it("names every member of the fake plugin's surface: the real plugin's differs or lacks it", () => {
    const fake = new FakeStructPlugin();
    const members = [
      ...Object.keys(fake.models).map((k) => `models.${k}`),
      // `commands.has` is on the surface as it is
      ...Object.keys(fake.commands)
        .filter((k) => k !== 'has')
        .map((k) => `commands.${k}`),
      'children',
      'node',
    ];
    const listed = FakePluginGaps.map((g) => g.member);
    expect(new Set(listed).size).toBe(listed.length);
    // Every member of the fake has a gap that names it (a model by its name, a helper by its call).
    for (const m of members) {
      const name = m.split('.').pop()!;
      expect(
        listed.some((l) => l.includes(m) || l.split(/[,()+ ]+/).includes(name)),
        `no gap for ${m}`,
      ).toBe(true);
    }
    // A model the real plugin does not have under the same name is a gap and nothing else (picked, runs).
    const real_ = real.plugin.models as unknown as Record<string, unknown>;
    const absent = Object.keys(fake.models).filter((k) => !(k in real_));
    expect(absent.sort()).toEqual(['picked', 'runs']);
  });
});

describe("the stories' read policy", () => {
  const defaults = storyPolicyDefaults(['www.ebi.ac.uk']);
  const judge = (location: string, origin: ReadOrigin = 'file') => judgeRead(location, origin, defaults);

  it('refuses a fixture location outside the set (the policy names no host for `fixture:`): the manager fails it', async () => {
    const manager = new ServedFixtureAssets();
    for (const url of ['fixture:../x', 'fixture:x/../../y.cif', 'fixture:missing.cif']) {
      await expect(Promise.resolve(manager.resolve(Asset.Url(url), 'string').run()), url).rejects.toThrow(
        /Not a fixture/,
      );
    }
  });

  it('allows a listed host, a fixture and a data URI, and refuses the rest', () => {
    for (const origin of ['person', 'host', 'file', 'link'] as const) {
      const ok = judge('https://www.ebi.ac.uk/pdbe/entry-files/download/1cbs.bcif', origin);
      expect(ok.allowed).toBe(true);
      // a redirect is refused: the grant says `error`, so a listed host cannot send the read elsewhere
      expect((ok as { redirect: string }).redirect).toBe('error');
      expect(judge('fixture:1crn.cif', origin).allowed).toBe(true);
    }
    expect(judge('https://example.org/x.cif').allowed).toBe(false);
    // `data:` for a story's inline audio, within the policy's bound; never `blob:`
    expect(judge('data:audio/mpeg;base64,AAAA').allowed).toBe(true);
    expect(judge('blob:https://www.ebi.ac.uk/1234').allowed).toBe(false);
  });
});
