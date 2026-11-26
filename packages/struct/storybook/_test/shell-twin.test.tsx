// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { fixtureAssets, manualClock } from '@molstar/struct-plugin/testing';
import { mock } from '../src/_stories/support/mock-frame.js';
import { createRealPlugin, type RealPlugin } from '../src/_stories/support/real-plugin.js';
import { ShellMock } from '../src/_stories/mocks/Shell/shell-mock.js';

// The twin of the Shell mock on the real plugin: the same composition as the story (its ports the tests'), the shell
// over its models, every plugin action a command of the plugin's.

let real: RealPlugin;
beforeAll(async () => {
  real = await createRealPlugin({ assets: fixtureAssets(), clock: manualClock() });
  // the file's text goes in as data: jsdom's `File` is not one the engine reads
  const text = readFileSync(resolve(import.meta.dirname, '../../../../data/examples/1cbs_updated.cif'), 'utf8');
  const loaded = await real.plugin.api.data.loadData({ data: text, format: 'mmcif' }, { origin: 'host' });
  expect(loaded.ok).toBe(true);
  await real.plugin.settle();
});
afterAll(async () => {
  await real?.dispose();
});

const flush = () => new Promise<void>((r) => setTimeout(r, 0));

describe('the Shell mock on the real plugin', () => {
  it('lists the real scene and its eye runs scene.set-visibility', async () => {
    const el = mock(() => <ShellMock real={real} options={{ open: 'scene' }} />);
    document.body.append(el);
    try {
      await flush();
      const rows = [...el.querySelectorAll('[role="treeitem"]')];
      expect(rows.length).toBeGreaterThan(1);
      const eye = [...el.querySelectorAll<HTMLElement>('[role="tree"] button')].find((b) =>
        /^Hide /.test(b.getAttribute('aria-label') ?? b.title ?? ''),
      );
      expect(eye).toBeTruthy();
      const before = real.surface.runs.value.length;
      eye!.click();
      await real.plugin.settle();
      const run = real.surface.runs.value.slice(before).find((r) => r.id === 'scene.set-visibility');
      expect(run?.ok).toBe(true);
    } finally {
      el.remove();
    }
  });

  it("runs data.load-url on the fixture from Empty's Load 1CBS", async () => {
    const empty = await createRealPlugin({ assets: fixtureAssets(), clock: manualClock() });
    const el = mock(() => <ShellMock real={empty} options={{ empty: true, open: 'home' }} />);
    document.body.append(el);
    try {
      await flush();
      expect(empty.plugin.models.scene.roots.value).toHaveLength(0);
      const load = [...el.querySelectorAll('button')].find((b) => /Load 1CBS/.test(b.textContent ?? ''));
      expect(load).toBeTruthy();
      load!.click();
      await flush();
      const run = empty.surface.runs.value.find((r) => r.id === 'data.load-url');
      expect((run?.args as { url: string }).url).toBe('fixture:1cbs_full.bcif');
      expect(run?.origin).toBe('host');
    } finally {
      el.remove();
      await empty.dispose();
    }
  });
});
