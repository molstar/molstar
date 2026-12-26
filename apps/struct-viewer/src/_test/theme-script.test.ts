// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { State } from '@molstar/core/reactive';
import { DefaultStructViewerSpec } from '@molstar/struct-viewer';
import { ThemeNames as Themes, type ThemeStorage, themeStore } from '@molstar/ui/styles/theme';
import { memoryStorage } from '@molstar/struct-plugin';
import { fixtureAssets, manualClock } from '@molstar/struct-plugin/testing';
import { appViewerSpec, type ComposeOptions, composeApp, ThemeStorageKey } from '../compose.js';
import { readUrlOptions } from '../url.js';

// The kept theme (viewer › Themes): the viewer side over a throwing storage, and the page's inline script (read by
// running it on the real `index.html`, so its key and attribute are checked against the viewer's).

const memory = (init: Record<string, string> = {}): ThemeStorage & { map: Map<string, string> } => {
  const map = new Map(Object.entries(init));
  return {
    map,
    getItem: (k) => map.get(k) ?? null,
    setItem: (k, v) => void map.set(k, v),
    removeItem: (k) => void map.delete(k),
  };
};
const blocked = () => {
  throw new Error('blocked');
};
const throwing: ThemeStorage = { getItem: blocked, setItem: blocked, removeItem: blocked };
const store = (storage: ThemeStorage) => themeStore(ThemeStorageKey, storage);

describe('the kept theme', () => {
  it('is read back, and an unknown or unavailable value is the spec’s default', () => {
    expect(store(memory({ [ThemeStorageKey]: 'blue' })).read()).toBe('blue');
    expect(store(memory({ [ThemeStorageKey]: 'toString' })).read()).toBeUndefined();
    expect(store(memory()).read()).toBeUndefined();
    expect(store(throwing).read()).toBeUndefined();
    // the spec's is the app's own: the kept one is the person's pick (forgotten, the spec's shows)
    expect(appViewerSpec(readUrlOptions('')).theme).toBe(DefaultStructViewerSpec().theme);
    expect(store(throwing).forget()).toBe(false);
  });

  it('keeps each change picked (none picked writes nothing), and a refusing storage never throws', () => {
    const theme = new State<(typeof Themes)[number] | undefined>('auto');
    const storage = memory();
    const stop = store(storage).follow(theme);
    theme.set('contrast');
    expect(storage.map.get(ThemeStorageKey)).toBe('contrast');
    theme.set(undefined);
    expect(storage.map.get(ThemeStorageKey)).toBe('contrast');
    stop();
    theme.set('light');
    expect(storage.map.get(ThemeStorageKey)).toBe('contrast');
    const stop2 = store(throwing).follow(theme);
    expect(() => theme.set('dark')).not.toThrow();
    stop2();
  });
});

describe('the page’s early theme script', () => {
  const html = readFileSync(resolve(__dirname, '../index.html'), 'utf8');
  const code = /<script id="early-theme">([\s\S]*?)<\/script>/.exec(html)?.[1] ?? '';
  // biome-ignore lint/nursery/noImpliedEval: the page's own inline script, run as the page would
  const run = () => new Function(code)();
  const root = document.documentElement;
  afterEach(() => {
    localStorage.clear();
    root.removeAttribute('data-msui-theme');
    root.style.background = '';
    vi.unstubAllGlobals();
    vi.restoreAllMocks();
  });

  it('sets the kept theme and its background on the root, under the key the viewer keeps it by', () => {
    expect(code).toContain(ThemeStorageKey);
    localStorage.setItem(ThemeStorageKey, 'dark');
    run();
    expect(root.getAttribute('data-msui-theme')).toBe('dark');
    expect(root.style.background).toBe('rgb(18, 20, 25)');
  });

  it('knows every theme, and auto follows the platform', () => {
    vi.stubGlobal('matchMedia', () => ({ matches: false }));
    for (const t of Themes) {
      localStorage.setItem(ThemeStorageKey, t);
      run();
      expect(root.getAttribute('data-msui-theme')).toBe(t);
      expect(root.style.background).not.toBe('');
    }
    vi.stubGlobal('matchMedia', () => ({ matches: true }));
    localStorage.setItem(ThemeStorageKey, 'auto');
    run();
    expect(root.style.background).toBe('rgb(18, 20, 25)');
  });

  it('does nothing for no value or an unknown one, and survives a blocked storage', () => {
    run();
    expect(root.hasAttribute('data-msui-theme')).toBe(false);
    localStorage.setItem(ThemeStorageKey, 'toString');
    run();
    expect(root.hasAttribute('data-msui-theme')).toBe(false);
    vi.spyOn(Storage.prototype, 'getItem').mockImplementation(() => {
      throw new Error('blocked');
    });
    expect(run).not.toThrow();
  });
});

describe('the app follows the theme', () => {
  const root = document.documentElement;
  afterEach(() => {
    root.removeAttribute('data-msui-theme');
    root.style.background = '';
  });
  const compose = async (
    search: string,
    storage: ThemeStorage,
    kept = memoryStorage(),
    keep?: ComposeOptions['keep'],
  ) => {
    const el = document.createElement('div');
    document.body.append(el);
    const app = await composeApp(el, search, {
      ports: { assets: fixtureAssets(), clock: manualClock(), persistKey: 'struct-viewer-theme-test', storage: kept },
      canvasHost: null,
      themeStorage: storage,
      ...(keep ? { keep } : {}),
    });
    return { ...app, el };
  };

  it('keeps <html> in step with each change, the key written, nothing after the viewer is disposed', async () => {
    const storage = memory({ [ThemeStorageKey]: 'blue' });
    const { viewer, plugin, el } = await compose('', storage);
    expect(root.getAttribute('data-msui-theme')).toBe('blue');
    await plugin.commands.run('settings.set', { area: 'layout', values: { theme: 'contrast' } }, { origin: 'person' });
    expect(root.getAttribute('data-msui-theme')).toBe('contrast');
    expect(storage.map.get(ThemeStorageKey)).toBe('contrast');
    await viewer.dispose();
    await plugin.dispose();
    el.remove();
    root.setAttribute('data-msui-theme', 'x');
  });

  it('with a layout not kept (`keep`) the theme is not either: one kept before is cleared, a pick not written', async () => {
    const storage = memory({ [ThemeStorageKey]: 'blue' });
    const stores = memoryStorage();
    const { viewer, plugin, el } = await compose('', storage, stores, { layout: false });
    try {
      expect(plugin.config.persist.keep).toMatchObject({ settings: true, layout: false });
      expect(viewer.theme.value).toBe(DefaultStructViewerSpec().theme);
      await plugin.commands.run('settings.set', { area: 'layout', values: { theme: 'dark' } }, { origin: 'person' });
      expect(viewer.theme.value).toBe('dark');
      expect(storage.map.has(ThemeStorageKey)).toBe(false);
    } finally {
      await viewer.dispose();
      await plugin.dispose();
      el.remove();
    }
    expect(await stores.keys('')).toEqual([]);
  });

  it('Storage lists the kept theme ("Theme · Dark"); Forget clears the key and the spec\'s theme shows', async () => {
    const storage = memory({ [ThemeStorageKey]: 'dark' });
    const { viewer, plugin, el } = await compose('', storage);
    try {
      expect(viewer.theme.value).toBe('dark');
      const kept = () => viewer.kept.value.map((k) => `${k.name} · ${k.value}`);
      expect(kept()).toEqual(['Theme · Dark']);
      // a pick is kept and listed as it is now
      await plugin.commands.run(
        'settings.set',
        { area: 'layout', values: { theme: 'contrast' } },
        { origin: 'person' },
      );
      expect(storage.map.get(ThemeStorageKey)).toBe('contrast');
      expect(kept()).toEqual(['Theme · High contrast']);
      await viewer.kept.value[0].forget();
      expect(storage.map.has(ThemeStorageKey)).toBe(false);
      expect(viewer.theme.value).toBe(DefaultStructViewerSpec().theme);
      expect(root.getAttribute('data-msui-theme')).toBe(DefaultStructViewerSpec().theme);
      expect(kept()).toEqual([]);
      // forgotten stays forgotten: the spec's theme shown is not written back
      await plugin.settle();
      expect(storage.map.has(ThemeStorageKey)).toBe(false);
    } finally {
      await viewer.dispose();
      await plugin.dispose();
      el.remove();
    }
  });

  it("a theme the URL names shows over the one the stores kept, and is not kept; the layout forgotten takes the key's", async () => {
    const kept = memoryStorage();
    const key = 'struct-viewer-theme-test/layout/v1';
    await kept.set(key, { version: 1, time: 0, value: { layout: { theme: 'dark' } } });
    const storage = memory({ [ThemeStorageKey]: 'dark' });
    const visit = async (search: string, f: (app: Awaited<ReturnType<typeof compose>>) => Promise<void>) => {
      const app = await compose(search, storage, kept);
      try {
        await f(app);
      } finally {
        await app.viewer.dispose();
        await app.plugin.dispose();
        app.el.remove();
      }
    };
    await visit('?theme=blue', async ({ viewer }) => {
      expect(viewer.theme.value).toBe('blue');
    });
    expect(storage.map.get(ThemeStorageKey)).toBe('dark');
    expect((await kept.get<any>(key))?.value.layout.theme).toBe('dark');
    await visit('', async ({ viewer, plugin }) => {
      expect(viewer.theme.value).toBe('dark');
      await plugin.commands.run('storage.forget', { store: 'layout' });
      expect(viewer.theme.value).toBe(DefaultStructViewerSpec().theme);
      expect(storage.map.has(ThemeStorageKey)).toBe(false);
    });
  });

  it("a first visit, nothing kept: the spec's theme, no pick, no Storage row, the key unwritten", async () => {
    const storage = memory();
    const { viewer, plugin, el } = await compose('', storage);
    try {
      expect(viewer.theme.value).toBe(DefaultStructViewerSpec().theme);
      expect((plugin.models.settings.get('layout') as { theme?: string }).theme).toBeUndefined();
      expect(viewer.kept.value).toEqual([]);
      await plugin.settle();
      expect(storage.map.has(ThemeStorageKey)).toBe(false);
    } finally {
      await viewer.dispose();
      await plugin.dispose();
      el.remove();
    }
  });

  it('an embedded viewer neither reads nor writes the shared key, nor touches <html>, and lists nothing kept', async () => {
    const storage = memory({ [ThemeStorageKey]: 'blue' });
    const { viewer, plugin, el } = await compose('?embedded=1', storage);
    expect(viewer.theme.value).not.toBe('blue');
    expect(viewer.kept.value).toEqual([]);
    await plugin.commands.run('settings.set', { area: 'layout', values: { theme: 'contrast' } }, { origin: 'person' });
    expect(storage.map.get(ThemeStorageKey)).toBe('blue');
    expect(root.hasAttribute('data-msui-theme')).toBe(false);
    await viewer.dispose();
    await plugin.dispose();
    el.remove();
  });
});
