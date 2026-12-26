// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import * as debugModes from '@molstar/core/util/debug';
import { isDebugMode, isTimingMode } from '@molstar/core/util/debug';
import { flush } from '@molstar/ui/dom';
import { railGroup } from '@molstar/ui/shell/layout';
import { MinimalStructPluginSpec, type StructPluginOptions } from '@molstar/struct-plugin';
import { fixtureAssets, manualClock } from '@molstar/struct-plugin/testing';
import { DefaultStructViewerSpec, type StructViewContext, type StructViewHost } from '../index.js';
import {
  createStructViewerHost,
  hostPluginSpec,
  hostViewerSpec,
  type StructHostOptions,
  type StructViewerHost,
  type StructViewerHostInit,
} from '../host.js';
import type { MountedElement } from '../mount.js';
import { viewerChunks } from './fixture.js';

// The hosts' embedding (viewer › Hosts › Embedding): a viewer made in an element by one call (v5's `Viewer.create`),
// sized by it, several on a page, each disposed with nothing left behind; v5's options mapped onto the specs.

const debugNow = () => debugModes.isDebugMode;
const timingNow = () => debugModes.isTimingMode;

const ports = (): StructPluginOptions => ({ assets: fixtureAssets(), clock: manualClock() });

const made: { host: StructViewerHost; el: HTMLElement }[] = [];
afterEach(async () => {
  for (const { host, el } of made.splice(0)) {
    await host.dispose();
    el.remove();
  }
});

async function embed(options: StructHostOptions = {}, id?: string) {
  await viewerChunks();
  const el = document.createElement('div');
  if (id) el.id = id;
  el.style.cssText = 'position: relative; width: 640px; height: 480px';
  document.body.append(el);
  const host = await createStructViewerHost(id ?? el, {
    pluginSpec: MinimalStructPluginSpec(),
    ports: ports(),
    options,
    canvasHost: null,
  });
  flush();
  made.push({ host, el });
  return { host, el };
}

/** The listeners added on the window and the document while `recording`, less those removed since. */
function trackListeners() {
  const live = new Set<string>();
  const state = { recording: true };
  const ids = new WeakMap<object, number>();
  let n = 0;
  const key = (t: object, type: string, fn: object, capture: unknown) => {
    if (!ids.has(fn)) ids.set(fn, n++);
    return `${t === window ? 'window' : 'document'}:${type}:${ids.get(fn)}:${!!(typeof capture === 'object' ? (capture as { capture?: boolean })?.capture : capture)}`;
  };
  const restore: (() => void)[] = [];
  for (const t of [window, document] as EventTarget[]) {
    // put back as found: the document's are its prototype's, so the own ones are deleted (assigned back, they would
    // shadow it, and a later file in the worker spying on `EventTarget.prototype` would not see the document's calls)
    const ownAdd = Object.hasOwn(t, 'addEventListener');
    const ownRemove = Object.hasOwn(t, 'removeEventListener');
    const add = t.addEventListener;
    const remove = t.removeEventListener;
    t.addEventListener = function (type: string, fn: any, o?: any) {
      if (fn && state.recording) live.add(key(t, type, fn, o));
      return add.call(this, type, fn, o);
    };
    t.removeEventListener = function (type: string, fn: any, o?: any) {
      if (fn) live.delete(key(t, type, fn, o));
      return remove.call(this, type, fn, o);
    };
    restore.push(() => {
      if (ownAdd) t.addEventListener = add;
      else delete (t as Partial<EventTarget>).addEventListener;
      if (ownRemove) t.removeEventListener = remove;
      else delete (t as Partial<EventTarget>).removeEventListener;
    });
  }
  return {
    live,
    state,
    stop: () => {
      for (const r of restore) r();
    },
  };
}

describe('the sidebar is the page’s to say (viewer › Layout, The start)', () => {
  const make = async (init: Partial<StructViewerHostInit>) => {
    await viewerChunks();
    const el = document.body.appendChild(document.createElement('div'));
    const host = await createStructViewerHost(el, {
      pluginSpec: MinimalStructPluginSpec(),
      ports: ports(),
      canvasHost: null,
      ...init,
    });
    made.push({ host, el });
    return host;
  };
  // no fixture has it: what is asked is the point, not what comes
  const load = { kind: 'entry', source: 'pdb', ids: ['9zzz'] } as const;

  it('its element says what is on and what there is, until it is disposed', async () => {
    const { host, el } = await embed();
    const { molstar } = el as MountedElement;
    expect(molstar!.app).toBe(host);
    expect(await molstar!.describe()).toBe(await host.plugin.describe());
    expect(await molstar!.describe({ can: 'camera.reset' })).toMatch(/^camera\.reset/);
    await host.dispose();
    expect([(el as MountedElement).molstar, el.dataset.molstar]).toEqual([undefined, undefined]);
  });

  it('opens on Home, on Scene where the page loads something, on the tab it names', async () => {
    expect((await make({})).shown.value).toBe('core.tab.home');
    expect((await make({ loads: [load] })).shown.value).toBe('core.tab.scene');
    expect((await make({ loads: [load], options: { view: 'help' } })).shown.value).toBe('core.tab.help');
    // Home left out, nothing named: the first there is
    const less = { overrides: { 'core.tab.home': null } } as const;
    expect((await make({ viewerSpec: less })).shown.value).toBe('core.tab.scene');
    // embedded: no panel, and its button brings Scene
    const small = await make({ loads: [load], options: { embedded: true } });
    expect(small.shown.value).toBeUndefined();
    await small.setPanel({ panel: 'full' });
    expect(small.shown.value).toBe('core.tab.scene');
    const typo = await make({ options: { view: 'scnee' } });
    expect(typo.shown.value).toBe('core.tab.home');
    expect(typo.plugin.models.log.entries.value.at(-1)?.text).toContain("no 'scnee' to open at start");
  });

  it('a later load of the page leaves Home for Scene, never a tab somebody chose', async () => {
    const a = await make({});
    await a.load(load);
    expect(a.shown.value).toBe('core.tab.scene');
    const b = await make({});
    await b.show('settings');
    await b.load(load);
    expect(b.shown.value).toBe('core.tab.settings');
    const c = await make({ options: { view: 'home' } });
    await c.load(load);
    expect(c.shown.value).toBe('core.tab.home');
  });

  it('is shown, folded and sized by the page', async () => {
    const h = await make({ options: { panel: 'hidden', panelWidth: 300 } });
    expect(h.shown.value).toBeUndefined();
    await h.show('scene');
    expect(h.shown.value).toBe('core.tab.scene');
    const { value } = h.viewer.shell.layout;
    expect(railGroup(value)?.size).toBe(300);
    await h.setPanel({ panel: 'collapsed' });
    expect(h.shown.value).toBeUndefined();
    // a width is a width: the panel stays as it is
    await h.setPanel({ width: 420 });
    expect(h.shown.value).toBeUndefined();
    expect(railGroup(h.viewer.shell.layout.value)?.size).toBe(420);
    await expect(h.show('nope')).rejects.toMatchObject({ code: 'struct.viewer.unknown-view' });
  });
});

describe('a value that is none (viewer › Hosts, Values)', () => {
  it('is refused by name, from a method, an option, a command; so is a method after the end', async () => {
    const { host } = await embed({}, 'values');
    const refused = async (p: Promise<unknown>) =>
      p.then(
        () => 'taken',
        (e: Error) => e.message,
      );
    expect(await refused(host.setTheme('drak' as never))).toContain("did you mean 'dark'?");
    expect(await refused(host.setPanel({ panel: 'colapsed' as never }))).toContain("did you mean 'collapsed'?");
    for (const width of [Number.NaN, 99999, -5, 0])
      expect(await refused(host.setPanel({ width })), String(width)).toContain('from 180 to 1200');
    await host.show('export', { section: 'imge' });
    host.plugin.models.log.flush();
    const last = host.plugin.models.log.entries.value.filter((e) => e.code === 'struct.viewer.unknown-section');
    expect(last.map((e) => e.text).join()).toMatch(/no section 'imge'; it has .*image.*; did you mean 'image'\?/);
    await host.show('home');
    expect(await refused(host.setPanel('collapsed' as never))).toContain("'collapsed' is not an object");
    expect(host.shown.value).toBe('core.tab.home');
    expect(await host.viewer.run('view.set-layout', { width: 99999 })).toMatchObject({ ok: false });
    for (const options of [{ panel: 'colapsed' }, { panelWidth: 1e5 }, { theme: 'drak' }])
      expect(await refused(embed(options as never)), JSON.stringify(options)).not.toBe('taken');
    await host.dispose();
    for (const call of [host.setTheme('dark'), host.setPanel({ width: 300 }), host.show('scene')])
      await expect(call).rejects.toMatchObject({ code: 'struct.viewer.disposed' });
  });

  it('the page’s theme is not the person’s: kept nowhere, a later pick over it', async () => {
    const { host } = await embed({}, 'page-theme');
    const { settings } = host.plugin.models;
    const kept = vi.spyOn(settings as unknown as { keep(s: string): void }, 'keep');
    await host.viewer.run('settings.set', { area: 'layout', values: { theme: 'light' } });
    expect(host.viewer.theme.value).toBe('light');
    kept.mockClear();
    await host.setTheme('dark');
    expect(host.viewer.theme.value).toBe('dark');
    expect(kept).not.toHaveBeenCalled();
    await host.viewer.run('settings.set', { area: 'layout', values: { theme: 'light' } });
    expect(host.viewer.theme.value).toBe('light');
  });

  it('a piece’s view loads through its context', async () => {
    let load!: StructViewHost['load'];
    await viewerChunks();
    const el = document.body.appendChild(document.createElement('div'));
    const view = { mount: (_: HTMLElement, c: StructViewContext) => ((load = c.viewer.load), () => {}) };
    const host = await createStructViewerHost(el, {
      pluginSpec: MinimalStructPluginSpec(),
      ports: ports(),
      canvasHost: null,
      viewerSpec: { overrides: { 'core.frame.status': { view } } },
    });
    made.push({ host, el });
    // no fixture has it: that it was asked, and Scene shown for it, is the point
    expect(await load({ kind: 'entry', source: 'pdb', ids: ['9zzz'] })).toMatchObject([{ ok: false }]);
    expect(host.shown.value).toBe('core.tab.scene');
  });
});

describe('embedding: a viewer in an element by one call', () => {
  it('two on a page; one disposed leaves no listener, root or plugin; the other keeps working', async () => {
    // the first made before the tracking: what a page installs once (the DOM runtime's delegated events) is in
    const a = await embed({}, 'first-viewer');
    const tracked = trackListeners();
    let b: Awaited<ReturnType<typeof embed>>;
    try {
      b = await embed();
      tracked.state.recording = false;
      expect(a.el.querySelector('[data-struct-viewer]')).not.toBeNull();
      expect(b.el.querySelector('[data-struct-viewer]')).not.toBeNull();
      // each its own plugin and viewer (one viewer a plugin), sized by its element (the root fills it)
      expect(a.host.plugin).not.toBe(b.host.plugin);
      expect(b.host.viewer.root.parentElement).toBe(b.el);
      expect(tracked.live.size).toBeGreaterThan(0);

      await b.host.dispose();
      await b.host.dispose(); // twice is once
      expect([...tracked.live]).toEqual([]);
    } finally {
      tracked.stop();
    }
    expect(b.el.childElementCount).toBe(0);
    expect((await b.host.plugin.commands.run('view.open' as never, { view: 'scene' } as never)).ok).toBe(false);

    // the other keeps working: its views open, its commands run
    expect((await a.host.viewer.run('view.open', { view: 'scene' })).ok).toBe(true);
    expect((await a.host.viewer.run('view.set-layout', { panel: 'collapsed' })).ok).toBe(true);
    expect(a.el.querySelector('[data-struct-viewer]')).toBe(a.host.viewer.root);
  });

  it("the core's debug and timing modes: held while a host that set them lives, put back after the last", async () => {
    expect([isDebugMode, isTimingMode]).toEqual([false, false]);
    const a = await embed({ debug: true, timing: true });
    const b = await embed({ debug: true });
    await a.host.dispose();
    expect([debugNow(), timingNow()]).toEqual([true, false]);
    await b.host.dispose();
    expect([debugNow(), timingNow()]).toEqual([false, false]);
  });

  it('takes an element id; a missing one rejects before anything is made', async () => {
    const { host, el } = await embed({}, 'by-id');
    expect(host.viewer.root.parentElement).toBe(el);
    await expect(createStructViewerHost('no-such-element')).rejects.toThrow(/no-such-element/);
  });

  it("v5's options: the panel, the embedded layout, the theme, the device's and the look's defaults", async () => {
    const { host } = await embed({
      panel: 'hidden',
      theme: 'dark',
      pixelScale: 1.5,
      pickPadding: 2,
      transparency: 'blended',
      pdbProvider: 'rcsb',
      stats: true,
    });
    // the canvas's display of frame times and memory, on for the run
    expect(host.plugin.models.settings.get('device')).toMatchObject({ stats: { name: 'on' } });
    expect(host.viewer.shell.railShown.value).toBe(false);
    expect(host.viewer.theme.value).toBe('dark');
    expect(host.plugin.models.settings.get('device')).toMatchObject({
      pixelScale: 1.5,
      pickPadding: 2,
      transparency: 'blended',
    });
    expect(host.plugin.config.data.providers.pdb).toBe('rcsb');

    const embedded = await embed({ embedded: true, panel: 'collapsed' });
    expect(embedded.host.viewer.shell.modeOption.value).toBe('embedded');

    const spec = hostPluginSpec(
      { features: [], config: { canvas: { lookDefaults: { marking: { markSecondaryColor: 1 } } } } },
      { illumination: true, volumeStreamingServer: null, debug: true },
    );
    expect(spec.config).toMatchObject({
      canvas: {
        lookDefaults: {
          marking: { markSecondaryColor: 1 },
          illumination: { on: true },
        },
      },
      volume: { streaming: { server: null } },
      reporting: { log: { debug: true } },
    });
    expect(hostViewerSpec(DefaultStructViewerSpec(), { splash: false }).splash).toBe(false);
    const background = { light: 0xffffff, dark: '#16202b' };
    expect(hostViewerSpec(DefaultStructViewerSpec(), { background }).background).toBe(background);
    await embedded.host.setTheme('dark');
    expect(embedded.host.viewer.theme.value).toBe('dark');
  });
});
