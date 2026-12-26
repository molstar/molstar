// @vitest-environment jsdom
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { uiHistory } from '../ui-history.js';
import { DarkTokens, LightTokens } from '@molstar/seq-core/render';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { RecordingContext } from '../canvas/_test/recording.js';
import { adoptStyles, releaseStyles } from '@molstar/ui/styles/registry';
import { readThemeTokens } from '../canvas/theme-tokens.js';
import { viewerItem } from '../config.js';
import { DefaultSeqViewerSpec } from '../default-spec.js';
import { createSeqViewer, type SeqViewer } from '../viewer.js';
import { proteinOnGene } from './fixture.js';
import { type Frames, installFrames } from './frames.js';

// The token table from CSS (_spec/composition.md "Canvas2D backend", Tokens) in a DOM (jsdom, with a stubbed computed
// style), and a theme switch through the attribute.

// the observers counted here are the canvas mount's: the toolbar's are `toolbar.test.ts`'s
const canvasOnly = () => ({ ...DefaultSeqViewerSpec(), ui: { canvas: true as const, history: uiHistory } });

let frames: Frames;
let viewer: SeqViewer | undefined;
/** The custom properties the stubbed computed style holds, by the theme on the document element. */
let css: Record<string, Record<string, string>> = {};
const observers = { observed: 0, disconnected: 0 };
const RealMutationObserver = globalThis.MutationObserver;

class CountingObserver extends RealMutationObserver {
  override observe(target: Node, options?: MutationObserverInit) {
    observers.observed++;
    super.observe(target, options);
  }
  override disconnect() {
    observers.disconnected++;
    super.disconnect();
  }
}

beforeEach(() => {
  frames = installFrames();
  css = {};
  observers.observed = observers.disconnected = 0;
  vi.stubGlobal('MutationObserver', CountingObserver);
  vi.stubGlobal(
    'ResizeObserver',
    class {
      observe() {}
      unobserve() {}
      disconnect() {}
    },
  );
  vi.spyOn(HTMLElement.prototype, 'clientWidth', 'get').mockReturnValue(600);
  vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockImplementation(function (this: HTMLCanvasElement) {
    return ((this as any).__ctx ??= new RecordingContext());
  });
  vi.spyOn(document.defaultView!, 'getComputedStyle').mockImplementation((() => {
    const theme = document.documentElement.getAttribute('data-msui-theme') ?? 'light';
    const props = css[theme] ?? {};
    return { getPropertyValue: (n: string) => props[n] ?? '', colorScheme: '' } as unknown as CSSStyleDeclaration;
  }) as typeof getComputedStyle);
});

afterEach(() => {
  viewer?.retire();
  viewer = undefined;
  frames.restore();
  vi.restoreAllMocks();
  vi.unstubAllGlobals();
  document.documentElement.removeAttribute('data-msui-theme');
  document.body.innerHTML = '';
});

async function mount(items: [any, unknown][] = []) {
  const target = document.createElement('div');
  document.body.appendChild(target);
  const v = createSeqViewer({ ...canvasOnly(), config: items }, target);
  viewer = v;
  await v.load(proteinOnGene());
  await v.settle();
  // the header entries' icons are a lazy chunk asked at the first layout (in `settle`'s draw): a second settle waits
  // for it (`loaded`), not a turn of the loop. Files share the module registry (`isolate: false`): whether another
  // file had loaded the chunk decided whether one turn was enough, and a late landing drew a frame inside a test.
  await v.settle();
  frames.flush();
  return v;
}

const tick = () => new Promise<void>((r) => setTimeout(r, 0));

describe('the token reader', () => {
  it('reads the computed style, and falls back per token to the theme the root shows', () => {
    css.light = { '--msui-bg': '#102030', '--seq-track': 'rgb(1, 2, 3)', '--msui-font-mono': ' monospace ' };
    const t = readThemeTokens(document.body);
    expect(t.colors['msui-bg']).toBe(0x102030ff);
    expect(t.colors['seq-track']).toBe(0x010203ff);
    expect(t.colors['msui-fg']).toBe(LightTokens.colors['msui-fg']);
    expect(t.fonts.mono).toBe('monospace');
    expect(t.fonts.sans).toBe(LightTokens.fonts.sans);

    document.documentElement.dataset.msuiTheme = 'dark';
    css.dark = {};
    const d = readThemeTokens(document.body);
    expect(d.theme).toBe('dark');
    expect(d.version).toBe(DarkTokens.version);
  });

  it('the window and the rail in use are in the accent the root has: a theme’s, a host’s own; `--seq-window` over it', () => {
    document.documentElement.dataset.msuiTheme = 'contrast';
    css.contrast = { '--msui-accent': '#ffd60a' };
    const t = readThemeTokens(document.body);
    expect(t.colors['msui-accent']).toBe(0xffd60aff);
    expect(t.colors['seq-window']).toBe(0xffd60aff);
    css.contrast = { '--msui-accent': '#ffd60a', '--seq-window': '#112233' };
    expect(readThemeTokens(document.body).colors['seq-window']).toBe(0x112233ff);
  });

  it('in a dark theme by another name: the dark table under the theme’s own page, wells, ruler and grips', () => {
    document.documentElement.dataset.msuiTheme = 'blue';
    css.blue = {
      '--msui-bg': '#2c3d4f',
      '--msui-surface': '#334455',
      '--msui-text-muted': '#c7ced3',
      '--msui-accent': '#7cb9e6',
    };
    const t = readThemeTokens(document.body);
    // what a spec's `light-dark()` and the color schemes pick by
    expect(t.theme).toBe('dark');
    expect(t.colors['msui-bg']).toBe(0x2c3d4fff);
    expect(t.colors['seq-wash']).toBe(0x2c3d4f33);
    expect(t.colors['seq-track']).toBe(0x334455ff);
    expect(t.colors['seq-ruler']).toBe(0xc7ced3ff);
    expect(t.colors['seq-grip']).toBe(0xc7ced3ff);
    expect(t.colors['seq-aa-polar']).toBe(DarkTokens.colors['seq-aa-polar']);
    // a page without the UI's styles: the name says it is dark
    css.blue = {};
    expect(readThemeTokens(document.body).version).toBe(DarkTokens.version);
    // a host's own colors over the theme's
    css.blue = { '--msui-surface': '#334455', '--seq-track': '#111111' };
    expect(readThemeTokens(document.body).colors['seq-track']).toBe(0x111111ff);
  });

  it('in light and dark: the well, the ruler and the grips are the table’s, whatever the UI’s surfaces are', () => {
    for (const [name, table] of [
      ['light', LightTokens],
      ['dark', DarkTokens],
    ] as const) {
      document.documentElement.dataset.msuiTheme = name;
      css[name] = { '--msui-surface': '#123456', '--msui-text-muted': '#654321', '--msui-accent': '#0a0b0c' };
      const t = readThemeTokens(document.body);
      for (const n of ['seq-track', 'seq-ruler', 'seq-grip'] as const) expect(t.colors[n]).toBe(table.colors[n]);
      expect(t.colors['msui-text-muted']).toBe(0x654321ff);
      expect(t.colors['seq-window']).toBe(0x0a0b0cff);
    }
  });

  it('takes the theme of the nearest ancestor over the document element', () => {
    document.documentElement.dataset.msuiTheme = 'light';
    const holder = document.createElement('section');
    holder.dataset.msuiTheme = 'dark';
    const child = document.createElement('div');
    holder.appendChild(child);
    document.body.appendChild(holder);
    expect(readThemeTokens(child).theme).toBe('dark');
    expect(readThemeTokens(document.body).theme).toBe('light');
  });
});

describe('the mounted viewer', () => {
  it('draws with the root’s table', async () => {
    css.light = { '--msui-bg': '#102030' };
    const v = await mount();
    expect(v.tokens.colors['msui-bg']).toBe(0x102030ff);
  });

  it('a switch of data-msui-theme gives a new table, a frame and a new version; the SVG follows', async () => {
    document.documentElement.dataset.msuiTheme = 'light';
    css.light = {};
    css.dark = { '--msui-bg': '#010203' };
    const v = await mount();
    const before = v.tokens.version;
    const moved: number[] = [];
    v.tokensVersion.listen((x) => moved.push(x));
    const drawn = v.counts.frames;
    document.documentElement.dataset.msuiTheme = 'dark';
    await tick();
    expect(v.tokens.version).not.toBe(before);
    expect(v.tokens.theme).toBe('dark');
    expect(moved).toEqual([v.tokens.version]);
    frames.flush();
    expect(v.counts.frames).toBeGreaterThan(drawn);
    const svg = await v.renderSvg();
    expect(svg.svg.toLowerCase()).toContain('#010203');
  });

  it('the corners follow the surface’s radius, laid out again: square at 0, less under a CSS squircle', async () => {
    document.documentElement.dataset.msuiTheme = 'light';
    css.light = {};
    css.dark = { '--msui-radius-lg': '0' };
    const v = await mount();
    const rounded = async () => (await v.renderSvg()).svg.match(/<path[^>]*C[^>]*>/g)?.length ?? 0;
    expect(v.context.renderConfig.squircleMax).toBe(8);
    const round = await rounded();
    document.documentElement.dataset.msuiTheme = 'dark';
    await tick();
    frames.flush();
    expect(v.context.renderConfig.squircleMax).toBe(0);
    expect(await rounded()).toBeLessThan(round);
    css.dark = { '--msui-radius-lg': '12px', '--msui-corner-shape': 'squircle' };
    expect(readThemeTokens(document.body).radius).toBe(8);
    // no unit: people write a bare 0; another number is no length
    css.dark = { '--msui-radius-lg': '5' };
    expect(readThemeTokens(document.body).radius).toBe(8);
  });

  it('an unchanged theme keeps the version and asks for no frame', async () => {
    document.documentElement.dataset.msuiTheme = 'dark';
    css.dark = {};
    const v = await mount();
    const tokens = v.tokens;
    const moved: number[] = [];
    v.tokensVersion.listen((x) => moved.push(x));
    const drawn = v.counts.frames;
    // the attribute is written again with the same theme
    document.documentElement.setAttribute('data-msui-theme', 'dark');
    await tick();
    frames.flush();
    expect(v.tokens).toBe(tokens);
    expect(moved).toEqual([]);
    expect(v.counts.frames).toBe(drawn);
  });

  it('a host’s own accent, and the UI’s styles adopted after the mount, are drawn too', async () => {
    document.documentElement.dataset.msuiTheme = 'contrast';
    css.contrast = {};
    const v = await mount();
    // the styles come with the page's first UI part, after the canvas
    css.contrast = { '--msui-accent': '#ffd60a' };
    adoptStyles(document);
    await tick();
    expect(v.tokens.colors['seq-window']).toBe(0xffd60aff);
    css.contrast = { '--msui-accent': '#00ff00' };
    document.body.style.setProperty('--msui-accent', '#00ff00');
    await tick();
    expect(v.tokens.colors['seq-window']).toBe(0x00ff00ff);
    document.body.removeAttribute('style');
    releaseStyles(document);
  });

  it('retire disconnects the observer', () => {
    const holder = document.createElement('div');
    holder.dataset.msuiTheme = 'light';
    document.body.appendChild(holder);
    const target = document.createElement('div');
    holder.appendChild(target);
    const v = createSeqViewer(canvasOnly(), target);
    expect(observers.observed).toBeGreaterThan(0);
    const before = observers.disconnected;
    v.retire();
    expect(observers.disconnected).toBe(before + 1);
  });

  it('theme.source: config keeps the config’s table and observes nothing', async () => {
    css.light = { '--msui-bg': '#102030' };
    css.dark = { '--msui-bg': '#102030' };
    const v = await mount([[viewerItem('theme.source'), 'config']]);
    expect(v.tokens).toBe(v.context.tokens);
    expect(observers.observed).toBe(0);
    document.documentElement.dataset.msuiTheme = 'dark';
    await tick();
    expect(v.tokens).toBe(v.context.tokens);
  });
});
