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
import {
  DefaultStructViewerSpec,
  keepTheme,
  readStoredTheme,
  type ThemeStorage,
  ThemeStorageKey,
} from '@molstar/struct-viewer';
import { fixtureAssets, manualClock } from '@molstar/struct-plugin/testing';
import { appViewerSpec, composeApp } from '../compose.js';
import { readUrlOptions } from '../url.js';

// The kept theme (viewer › Themes): the viewer side over a throwing storage, and the page's inline script (read by
// running it on the real `index.html`, so its key and attribute are checked against the viewer's).

const memory = (init: Record<string, string> = {}): ThemeStorage & { map: Map<string, string> } => {
  const map = new Map(Object.entries(init));
  return { map, getItem: (k) => map.get(k) ?? null, setItem: (k, v) => void map.set(k, v) };
};
const throwing: ThemeStorage = {
  getItem: () => {
    throw new Error('blocked');
  },
  setItem: () => {
    throw new Error('blocked');
  },
};
const Themes = ['auto', 'light', 'dark', 'blue', 'contrast'] as const;

describe('the kept theme', () => {
  it('is read back, and an unknown or unavailable value is the spec’s default', () => {
    expect(readStoredTheme(memory({ [ThemeStorageKey]: 'blue' }))).toBe('blue');
    expect(readStoredTheme(memory({ [ThemeStorageKey]: 'toString' }))).toBeUndefined();
    expect(readStoredTheme(memory())).toBeUndefined();
    expect(readStoredTheme(throwing)).toBeUndefined();
    expect(appViewerSpec(readUrlOptions(''), throwing).theme).toBe(DefaultStructViewerSpec().theme);
    expect(appViewerSpec(readUrlOptions(''), memory({ [ThemeStorageKey]: 'dark' })).theme).toBe('dark');
  });

  it('keeps each change, and a refusing storage never throws', () => {
    const theme = new State<(typeof Themes)[number]>('auto');
    const storage = memory();
    const stop = keepTheme(theme, storage);
    theme.set('contrast');
    expect(storage.map.get(ThemeStorageKey)).toBe('contrast');
    stop();
    theme.set('light');
    expect(storage.map.get(ThemeStorageKey)).toBe('contrast');
    const stop2 = keepTheme(theme, throwing);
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
  const compose = async (search: string, storage: ThemeStorage) => {
    const el = document.createElement('div');
    document.body.append(el);
    const app = await composeApp(el, search, {
      ports: { assets: fixtureAssets(), clock: manualClock(), persistKey: 'struct-viewer-theme-test' },
      canvasHost: null,
      themeStorage: storage,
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

  it('an embedded viewer neither reads nor writes the shared key, nor touches <html>', async () => {
    const storage = memory({ [ThemeStorageKey]: 'blue' });
    const { viewer, plugin, el } = await compose('?embedded=1', storage);
    expect(viewer.theme.value).not.toBe('blue');
    await plugin.commands.run('settings.set', { area: 'layout', values: { theme: 'contrast' } }, { origin: 'person' });
    expect(storage.map.get(ThemeStorageKey)).toBe('blue');
    expect(root.hasAttribute('data-msui-theme')).toBe(false);
    await viewer.dispose();
    await plugin.dispose();
    el.remove();
  });
});
