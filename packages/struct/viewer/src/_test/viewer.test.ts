// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { flush } from '@molstar/ui/dom';
import { ordered, overridden } from '@molstar/ui/contribution-order';
import { BandMaxShare } from '@molstar/ui/shell/layout';
import { State } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { standInCanvasHost } from '@molstar/struct-plugin/testing-canvas';
import { hostCanvasHost } from '../host.js';
import {
  type CanvasHostMaker,
  createStructViewer,
  DefaultStructViewerSpec,
  domCanvasHost,
  hoverPlacement,
  type StructViewerSpec,
} from '../index.js';
import { resolvePlaces } from '../testing.js';

// `createStructViewer` over a real plugin (viewer › Composition): the spec's parts registered with the shell, the
// `view.*` commands mounted on the plugin, the page in the host's element; disposal takes all of it back; a spec naming
// an id nobody contributes fails before anything is made (EC-221).

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true });
});
afterAll(async () => {
  await plugin?.dispose();
});

function host() {
  const el = document.createElement('div');
  document.body.append(el);
  return el;
}

describe('createStructViewer', () => {
  it('mounts the shell over the plugin and disposes it', async () => {
    const el = host();
    const viewer = await createStructViewer(plugin, el);
    flush();
    try {
      const root = el.querySelector('[data-struct-viewer]')!;
      expect(root).toBeTruthy();
      expect(root.getAttribute('data-msui-theme')).toBe('auto');
      // the rail's tabs in the spec's order, the foot after the work
      const rail = [...root.querySelectorAll('nav button[aria-label]')].map((b) => b.getAttribute('aria-label'));
      expect(rail.slice(0, 5)).toEqual(['Home', 'Scene', 'Selection', 'Snapshots', 'Export']);
      expect(rail.indexOf('History')).toBeGreaterThan(rail.indexOf('Snapshots'));
      // the page's commands, on the plugin while the viewer lives
      expect(plugin.commands.get('view.open')).toBeDefined();
      expect(plugin.extensions.list.value.some((e) => e.id === 'viewer')).toBe(true);
      // nothing loaded: Home open at start, the glass mark's stage, no toolbar
      expect(viewer.shell.layout.value.rail).toBe(true);
      expect(root.querySelector('[data-msui-stage]')).toBeTruthy();
      expect(root.querySelector('[data-msui-stage] [role="toolbar"]')).toBeNull();
    } finally {
      await viewer.dispose();
    }
    expect(el.childElementCount).toBe(0);
    expect(plugin.commands.get('view.open')).toBeUndefined();
    expect(plugin.extensions.list.value.some((e) => e.id === 'viewer')).toBe(false);
    el.remove();
  });

  it('places the hover label by the spec: the bottom right by default, the top right or beside the pointer', async () => {
    expect(DefaultStructViewerSpec().hoverLabel).toBe('bottom-right');
    expect(['bottom-right', 'top-right', 'cursor', 'auto', undefined].map((p) => hoverPlacement(p as never))).toEqual([
      'corner',
      'top-right',
      'cursor',
      'auto',
      'corner',
    ]);
    for (const [place, at] of [
      [undefined, 'corner'],
      ['top-right', 'top-right'],
      ['cursor', 'cursor'],
    ] as const) {
      const el = host();
      const spec = { ...DefaultStructViewerSpec(), ...(place ? { hoverLabel: place } : {}) };
      if (!place) delete (spec as { hoverLabel?: unknown }).hoverLabel;
      const viewer = await createStructViewer(plugin, el, spec);
      try {
        // a small stage keeps a chosen place (`auto` alone moves it there)
        viewer.stage.setSize(400, 300);
        expect(viewer.stage.hoverAt.value).toBe(at);
      } finally {
        await viewer.dispose();
        el.remove();
      }
    }
  });

  it('asks for the canvas’s code as it starts, before the page and the canvas are made (viewer › Ports › Canvas host)', async () => {
    const el = host();
    const calls: string[] = [];
    const canvasHost: CanvasHostMaker = () => {
      calls.push('made');
      return standInCanvasHost([400, 300]).host;
    };
    canvasHost.request = (backends, device) => {
      expect(backends).toBe(plugin.models.canvas.backends);
      expect(device).not.toHaveProperty('effects');
      calls.push(`asked, ${el.childElementCount} in the page`);
    };
    const viewer = await createStructViewer(plugin, el, undefined, { canvasHost });
    await viewer.dispose();
    el.remove();
    expect(calls).toEqual(['asked, 0 in the page', 'made']);
    // a host's own backend is the one asked for (v5's `webgl` is no device setting)
    const request = vi.spyOn(domCanvasHost, 'request').mockImplementation(() => {});
    hostCanvasHost({ graphicsBackend: 'webgl' }).request!(plugin.models.canvas.backends, {
      powerPreference: 'low-power',
    });
    expect(request.mock.calls[0][1]).toMatchObject({ backend: 'webgl', powerPreference: 'low-power' });
  });

  it('a part id nobody contributes fails creation naming it, and leaves nothing (EC-221)', async () => {
    const el = host();
    const spec: StructViewerSpec = { ...DefaultStructViewerSpec(), tabs: ['core.tab.scene', 'host.tab.notes'] };
    await expect(createStructViewer(plugin, el, spec)).rejects.toMatchObject({
      code: 'struct.viewer.unknown-part',
      data: { id: 'host.tab.notes' },
    });
    expect(el.childElementCount).toBe(0);
    expect(plugin.commands.get('view.open')).toBeUndefined();
    await expect(
      createStructViewer(plugin, el, { ...DefaultStructViewerSpec(), overrides: { 'core.tab.nope': null } }),
    ).rejects.toMatchObject({ code: 'struct.viewer.unknown-override' });
    el.remove();
  });

  it("orders tabs by id with '...' for the rest; an override removes a part, even one a list names", () => {
    const d = DefaultStructViewerSpec();
    const r = resolvePlaces({
      ...d,
      places: [
        ...d.places,
        { place: 'rail-tab', id: 'host.tab.notes', label: 'Notes', icon: 'pencil', view: { mount: () => () => {} } },
      ],
      tabs: ['core.tab.home', 'host.tab.notes', 'core.tab.snapshots', '...'],
      overrides: { 'core.tab.snapshots': null, 'core.tab.help': { label: 'Docs' } },
    });
    expect(r.tabs.map((t) => t.id)).toEqual([
      'core.tab.home',
      'host.tab.notes',
      'core.tab.scene',
      'core.tab.selection',
      'core.tab.export',
      'core.tab.history',
      'core.tab.settings',
      'core.tab.help',
    ]);
    expect(r.tabs.at(-1)?.label).toBe('Docs');
    expect(() => resolvePlaces({ ...d, cards: ['...', '...'] })).toThrow(/more than once/);
  });

  it("the shell's ordered under the lists, where its rules differ: a list without '...' keeps only what it names; an id named twice once", () => {
    const d = DefaultStructViewerSpec();
    const tabs = (order: string[]) => resolvePlaces({ ...d, tabs: order }).tabs.map((t) => t.id);
    // the shell's `ordered` puts the parts a list leaves out last; the viewer's lists leave them out
    const entries = [{ id: 'a' }, { id: 'b' }, { id: 'c' }];
    expect(ordered(entries, ['b'])).toEqual({ entries: [{ id: 'b' }, { id: 'a' }, { id: 'c' }] });
    expect(tabs(['core.tab.scene', 'core.tab.home'])).toEqual(['core.tab.scene', 'core.tab.home']);
    // the shell's refuses an id listed twice; the viewer's list takes it once
    expect(ordered(entries, ['a', 'a'])).toMatchObject({ refused: expect.any(String) });
    expect(tabs(['core.tab.home', 'core.tab.home'])).toEqual(['core.tab.home']);
    // the shell's refusals as the viewer's codes
    expect(() => resolvePlaces({ ...d, toolbar: ['core.toolbar.nope'] })).toThrow(
      expect.objectContaining({ code: 'struct.viewer.unknown-part', data: { id: 'core.toolbar.nope' } }),
    );
    expect(() => resolvePlaces({ ...d, tabs: ['...', 'core.tab.home', '...'] })).toThrow(
      expect.objectContaining({ code: 'struct.viewer.order-rest-twice' }),
    );
    // an override of an id no part has: the shell's ignores it, the viewer refuses it (EC-221)
    expect(overridden(entries, { z: null })).toEqual({ entries });
    expect(() => resolvePlaces({ ...d, overrides: { 'core.tab.nope': null } })).toThrow(
      expect.objectContaining({ code: 'struct.viewer.unknown-override' }),
    );
  });

  it("the bands' one cap is the least their parts give, a part without one the shell's 0.4", async () => {
    const el = host();
    const d = DefaultStructViewerSpec();
    const top = {
      place: 'stage-top' as const,
      id: 'host.top.ruler',
      label: 'Ruler',
      icon: 'ruler' as const,
      view: { mount: () => () => {} },
      shown: () => new State(true),
      maxShare: 0.6,
    };
    const viewer = await createStructViewer(plugin, el, { ...d, places: [...d.places, top] });
    try {
      viewer.shell.setArea(1000, 500);
      // the sequence band gives none: the shell's default, not the ruler's 0.6
      expect(viewer.shell.bands.capOf('host.top.ruler')).toBe(Math.floor(500 * BandMaxShare));
    } finally {
      await viewer.dispose();
      el.remove();
    }
  });

  it('a second viewer over one plugin fails with its code, the first untouched', async () => {
    const a = host();
    const first = await createStructViewer(plugin, a);
    const b = host();
    try {
      await expect(createStructViewer(plugin, b)).rejects.toMatchObject({ code: 'struct.viewer.plugin-taken' });
      expect(b.childElementCount).toBe(0);
      expect(plugin.commands.get('view.open')).toBeDefined();
    } finally {
      await first.dispose();
      a.remove();
      b.remove();
    }
  });

  it('works over the minimal plugin: what it lacks is not shown', async () => {
    const minimal = await testStructPlugin();
    const el = host();
    const viewer = await createStructViewer(minimal, el);
    try {
      flush();
      expect(minimal.commands.get('view.expand')).toBeDefined();
      expect(viewer.root.isConnected).toBe(true);
    } finally {
      await viewer.dispose();
      await minimal.dispose();
      el.remove();
    }
  });
});
