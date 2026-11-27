// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { fixtureAssets, manualClock } from '@molstar/struct-plugin/testing';
import { appPluginSpec, appPorts, appViewerSpec, composeApp } from '../compose.js';
import { readUrlOptions, runUrlLoads } from '../url.js';

// The app's composition (viewer › The app; F-URL-1): the default plugin and viewer specs, the page's ports with
// the app's persistence key, `?pdb=` loaded after ready as origin `url`; created headless (jsdom), the tests' ports.

describe('the app', () => {
  it('reads ?pdb= (ids by comma or space, invalid ones ignored) and ?embedded=', () => {
    expect(readUrlOptions('?pdb=1cbs, 4HHB x pdb_00001abc')).toEqual({
      pdb: ['1cbs', '4HHB', 'pdb_00001abc'],
      embedded: false,
    });
    expect(readUrlOptions('?embedded=1').embedded).toBe(true);
    expect(readUrlOptions('').pdb).toEqual([]);
  });

  it('reads ?snapshot-url= (a share link) and opens it first, as origin url', async () => {
    const url = 'https://state.test/get/abc';
    expect(readUrlOptions(`?snapshot-url=${encodeURIComponent(url)}&pdb=1cbs`).snapshotUrl).toBe(url);
    expect(readUrlOptions('?pdb=1cbs').snapshotUrl).toBeUndefined();
    const calls: unknown[][] = [];
    const plugin = {
      commands: { run: async (...a: unknown[]) => void calls.push(['run', ...a]) },
      api: { data: { loadEntry: async (...a: unknown[]) => void calls.push(['loadEntry', ...a]) } },
    };
    expect(
      await runUrlLoads(plugin as never, readUrlOptions(`?snapshot-url=${encodeURIComponent(url)}&pdb=1cbs`)),
    ).toBe(true);
    expect(calls).toEqual([
      ['run', 'session.open', { url }, { origin: 'url' }],
      ['loadEntry', { source: 'pdb', ids: ['1cbs'] }, { origin: 'url' }],
    ]);
  });

  it('composes the default plugin, the page ports and the default viewer; embedded by the URL only', () => {
    expect(appPluginSpec().features.map((f) => f.id)).toContain('snapshots');
    // the app's read policy: any public host for every origin (plugin › Security › Defaults)
    expect(appPluginSpec().config).toMatchObject({ security: { host: 'app' } });
    // the canvas's background follows the UI theme: the viewer spec's default (viewer › Themes)
    expect(appViewerSpec(readUrlOptions('')).backgroundFollowsTheme).toBe(true);
    expect(appPorts()).toMatchObject({ persistKey: 'struct-viewer' });
    expect(appViewerSpec(readUrlOptions('')).layout?.mode).toBe('auto');
    expect(appViewerSpec(readUrlOptions('?embedded=1')).layout?.mode).toBe('embedded');
  });

  it('creates the plugin and the viewer, then runs the URL loads as origin url (F-URL-1)', async () => {
    const el = document.createElement('div');
    document.body.append(el);
    const { plugin, viewer, loaded } = await composeApp(el, '?pdb=1cbs', {
      ports: { assets: fixtureAssets(), clock: manualClock(), persistKey: 'struct-viewer-test' },
      canvasHost: null,
    });
    const runs: { id: string; origin: string }[] = [];
    const sub = plugin.events.command.subscribe((e) => runs.push({ id: e.id, origin: e.origin }));
    try {
      expect(el.querySelector('[data-struct-viewer]')).toBeTruthy();
      expect(plugin.config.security.host).toBe('app');
      expect(await loaded).toBe(true);
      expect(runs).toContainEqual({ id: 'data.load-entry', origin: 'url' });
    } finally {
      sub.unsubscribe();
      await viewer.dispose();
      await plugin.dispose();
      el.remove();
    }
  });

  it('composes the geometry export: `export.geometry` and the Export tab’s Geometry section with its formats', async () => {
    expect(appPluginSpec().extensions?.map((e) => e.id)).toContain('geo-export');
    const el = document.createElement('div');
    document.body.append(el);
    const { plugin, viewer } = await composeApp(el, '', {
      ports: { assets: fixtureAssets(), clock: manualClock(), persistKey: 'struct-viewer-test' },
      canvasHost: null,
    });
    try {
      expect(plugin.commands.get('export.geometry')).toBeDefined();
      expect((await plugin.commands.run('view.export', {})).ok).toBe(true);
      const { loadExportPanel } = await import('@molstar/struct-viewer/views/export/export-view');
      await loadExportPanel();
      for (let i = 0; i < 8; i++) await Promise.resolve();
      const { flush } = await import('@molstar/ui/dom');
      flush();
      const geometry = el.querySelector<HTMLElement>('[data-section="geometry"]')!;
      geometry.querySelector<HTMLButtonElement>('button')!.click();
      flush();
      // the formats are a select: a format is picked once (ui styles §5, when a strip fits)
      const field = geometry.querySelector<HTMLButtonElement>('[aria-haspopup="listbox"]')!;
      field.click();
      flush();
      expect([...document.querySelectorAll('[role="option"]')].map((o) => o.textContent?.trim())).toEqual([
        'glTF',
        'STL',
        'OBJ',
        'USDZ',
      ]);
      field.click();
      flush();
      // nothing loaded and no view: Export greyed with the command's reason
      const action = [...geometry.querySelectorAll('button')].find((b) => b.textContent?.trim() === 'Export')!;
      expect(action.getAttribute('aria-disabled')).toBe('true');
    } finally {
      await viewer.dispose();
      await plugin.dispose();
      el.remove();
    }
  });
});
