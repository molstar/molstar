// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { fixtureAssets, manualClock } from '@molstar/struct-plugin/testing';
import { appPluginSpec, appPorts, appViewerSpec, composeApp } from '../compose.js';
import { readUrlOptions } from '../url.js';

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

  it('composes the default plugin, the page ports and the default viewer; embedded by the URL only', () => {
    expect(appPluginSpec().features.map((f) => f.id)).toContain('snapshots');
    // the app's read policy: any public host for every origin (plugin › Security › Defaults)
    expect(appPluginSpec().config).toMatchObject({ security: { host: 'app' } });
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
});
