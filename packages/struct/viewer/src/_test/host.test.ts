// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, describe, expect, it } from 'vitest';
import * as debugModes from '@molstar/core/util/debug';
import { isDebugMode, isTimingMode } from '@molstar/core/util/debug';
import { flush } from '@molstar/ui/dom';
import { MinimalStructPluginSpec, type StructPluginOptions } from '@molstar/struct-plugin';
import { fixtureAssets, manualClock } from '@molstar/struct-plugin/testing';
import { DefaultStructViewerSpec } from '../index.js';
import {
  createStructViewerHost,
  hostPluginSpec,
  hostViewerSpec,
  type StructHostOptions,
  type StructViewerHost,
} from '../host.js';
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

    const embedded = await embed({ embedded: true, panel: 'collapsed', controls: 'compact' });
    expect(embedded.host.viewer.shell.modeOption.value).toBe('embedded');

    const spec = hostPluginSpec(
      { features: [], config: { canvas: { lookDefaults: { marking: { markSecondaryColor: 1 } } } } },
      { illumination: true, backgroundColor: '#102030', volumeStreamingServer: null, debug: true },
    );
    expect(spec.config).toMatchObject({
      canvas: {
        lookDefaults: {
          marking: { markSecondaryColor: 1 },
          illumination: { on: true },
          background: { color: '#102030' },
        },
      },
      volume: { streaming: { server: null } },
      reporting: { log: { debug: true } },
    });
    // a host's background is the look's: the theme no longer picks the canvas's
    expect(hostViewerSpec(DefaultStructViewerSpec(), { backgroundColor: 0 }).backgroundFollowsTheme).toBe(false);
    expect(hostViewerSpec(DefaultStructViewerSpec(), { splash: false }).splash).toBe(false);
  });
});
