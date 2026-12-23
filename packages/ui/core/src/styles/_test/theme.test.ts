// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { State } from '@molstar/core/reactive';
import { render, ViewScope } from '../../dom/index.js';
import { defineStyles, adoptStyles, releaseStyles } from '../registry.js';
import { nextTheme, themeKind, themeKindOf, type ThemeName, themeOf, themeStore, type ThemeStorage } from '../theme.js';
import { onThemeChange, themeChanged, watchTheme, watchTokens } from '../theme-change.js';

const page = document.documentElement;
const tick = () => Promise.resolve();
const stops: (() => void)[] = [];
const watch = (el: Element, tokens?: string[]) => {
  const fn = vi.fn();
  stops.push(watchTheme(el, fn, { tokens }));
  return fn;
};
const box = (parent: Node = document.body, theme?: string) => {
  const el = document.createElement('div');
  if (theme) el.setAttribute('data-msui-theme', theme);
  parent.appendChild(el);
  return el;
};

afterEach(() => {
  for (const stop of stops.splice(0)) stop();
  document.body.replaceChildren();
  page.removeAttribute('data-msui-theme');
  page.removeAttribute('class');
  page.removeAttribute('style');
  vi.unstubAllGlobals();
  vi.restoreAllMocks();
});

describe('the themes', () => {
  it('are light or dark by name; auto is the system’s', () => {
    expect(['light', 'dark', 'blue', 'contrast', 'other', undefined].map((t) => themeKind(t, false))).toEqual([
      'light',
      'dark',
      'dark',
      'dark',
      'light',
      'light',
    ]);
    expect([themeKind('auto', false), themeKind('auto', true)]).toEqual(['light', 'dark']);
    expect(nextTheme('contrast')).toBe('auto');
  });

  it('the one an element shows: its nearest, out through shadow roots, else the page’s, else light', () => {
    expect(themeOf(box())).toBe('light');
    page.setAttribute('data-msui-theme', 'blue');
    expect(themeOf(box())).toBe('blue');
    const host = box(box(document.body, 'contrast'));
    const inside = box(host.attachShadow({ mode: 'open' }));
    expect(themeOf(inside)).toBe('contrast');
    expect(themeOf(box(inside, 'dark'))).toBe('dark');
    // with no CSS to say it, light or dark is the name's
    expect(themeKindOf(inside)).toBe('dark');
  });

  it('light or dark is what the CSS computes, whatever the name', () => {
    const el = box(document.body, 'custom');
    let scheme = 'dark';
    vi.spyOn(window, 'getComputedStyle').mockImplementation(() => ({ colorScheme: scheme }) as CSSStyleDeclaration);
    expect(themeKindOf(el)).toBe('dark');
    scheme = 'light dark';
    expect(themeKindOf(el)).toBe('light');
    vi.stubGlobal('matchMedia', () => ({ matches: true }));
    expect(themeKindOf(el)).toBe('dark');
  });
});

describe('a kept theme', () => {
  const memory = () => {
    const map = new Map<string, string>();
    const storage: ThemeStorage = {
      getItem: (k) => map.get(k) ?? null,
      setItem: (k, v) => void map.set(k, v),
      removeItem: (k) => void map.delete(k),
    };
    return { map, storage };
  };
  const blocked = () => {
    throw new Error('blocked');
  };

  it('is kept under the app’s key and read back; what is no theme is none', () => {
    const { map, storage } = memory();
    const store = themeStore('app/theme', storage);
    expect(store.read()).toBeUndefined();
    expect(store.write('blue')).toBe(true);
    expect(map.get('app/theme')).toBe('blue');
    expect(store.read()).toBe('blue');
    map.set('app/theme', 'toString');
    expect(store.read()).toBeUndefined();
    expect(store.forget()).toBe(true);
    expect(map.size).toBe(0);
  });

  it('follows what is picked until stopped; none picked writes nothing', () => {
    const { map, storage } = memory();
    const picked = new State<ThemeName | undefined>(undefined);
    const stop = themeStore('k', storage).follow(picked);
    expect(map.size).toBe(0);
    picked.set('contrast');
    picked.set(undefined);
    expect(map.get('k')).toBe('contrast');
    stop();
    picked.set('light');
    expect(map.get('k')).toBe('contrast');
  });

  it('a storage that refuses keeps nothing and never throws', () => {
    const store = themeStore('k', { getItem: blocked, setItem: blocked, removeItem: blocked });
    expect([store.read(), store.write('dark'), store.forget()]).toEqual([undefined, false, false]);
  });
});

describe('a watch of the theme', () => {
  it('tells a theme set on the element or around it, not one inside it or beside it', async () => {
    const outer = box();
    const el = box(outer);
    const fn = watch(el);
    box(el).setAttribute('data-msui-theme', 'dark');
    box(outer).setAttribute('data-msui-theme', 'dark');
    await tick();
    expect(fn).not.toHaveBeenCalled();
    let n = 0;
    for (const at of [page, outer, el]) {
      at.setAttribute('data-msui-theme', 'dark');
      await tick();
      expect(fn).toHaveBeenCalledTimes(++n);
    }
  });

  it('tells a switch once, however many elements it is written on', async () => {
    const outer = box();
    const fn = watch(box(outer));
    page.setAttribute('data-msui-theme', 'dark');
    outer.setAttribute('data-msui-theme', 'dark');
    outer.style.setProperty('--msui-bg', '#000');
    await tick();
    expect(fn).toHaveBeenCalledTimes(1);
  });

  it('tells a host’s own colors: a class, the theme’s colors and the tokens named in a style; no other style', async () => {
    const outer = box();
    const fn = watch(box(outer), ['--app-mark']);
    outer.style.width = '10px';
    outer.style.setProperty('--msui-panel', '10px');
    await tick();
    expect(fn).not.toHaveBeenCalled();
    outer.style.setProperty('--msui-accent', 'red');
    await tick();
    expect(fn).toHaveBeenCalledTimes(1);
    // the layout written on, the color as it was
    outer.style.setProperty('--msui-panel', '11px');
    await tick();
    expect(fn).toHaveBeenCalledTimes(1);
    page.style.setProperty('--app-mark', 'blue');
    await tick();
    expect(fn).toHaveBeenCalledTimes(2);
    page.className = 'night';
    await tick();
    expect(fn).toHaveBeenCalledTimes(3);
  });

  it('reaches out of a shadow root, and in it', async () => {
    const outer = box();
    const host = box(outer);
    const inner = box(host.attachShadow({ mode: 'open' }));
    const fn = watch(box(inner));
    let n = 0;
    for (const at of [inner, host, outer]) {
      at.setAttribute('data-msui-theme', 'dark');
      await tick();
      expect(fn).toHaveBeenCalledTimes(++n);
    }
  });

  it('an element moved follows its new place', async () => {
    const [a, b] = [box(), box()];
    const el = box(a);
    const fn = watch(el);
    b.append(el);
    a.setAttribute('data-msui-theme', 'dark');
    await tick();
    expect(fn).not.toHaveBeenCalled();
    b.setAttribute('data-msui-theme', 'dark');
    await tick();
    expect(fn).toHaveBeenCalledTimes(1);
    // from there its new parents' own colors too
    b.style.setProperty('--msui-bg', 'red');
    await tick();
    expect(fn).toHaveBeenCalledTimes(2);
  });

  it('tells the system’s changes: light or dark, contrast, forced colors', () => {
    const queries = new Map<string, EventTarget>();
    vi.stubGlobal('matchMedia', (q: string) => {
      const t = Object.assign(new EventTarget(), { matches: false });
      queries.set(q, t);
      return t;
    });
    const fn = watch(box());
    const asked = ['(prefers-color-scheme: dark)', '(prefers-contrast: more)', '(forced-colors: active)'];
    asked.forEach((q, i) => {
      queries.get(q)!.dispatchEvent(new Event('change'));
      expect(fn).toHaveBeenCalledTimes(i + 1);
    });
  });

  it('tells the UI’s styles adopted after it, and what a host says, once a burst', async () => {
    const fn = watch(box());
    defineStyles('theme-test', '.theme-test { color: red; }');
    adoptStyles(document);
    await tick();
    expect(fn).toHaveBeenCalledTimes(1);
    themeChanged();
    themeChanged(document);
    await tick();
    expect(fn).toHaveBeenCalledTimes(2);
    releaseStyles(document);
  });

  it('tells a host’s own color scheme: in a style, and by an attribute that changes the computed one', async () => {
    let scheme = 'dark';
    vi.spyOn(window, 'getComputedStyle').mockImplementation(
      () => ({ colorScheme: scheme, getPropertyValue: () => '' }) as unknown as CSSStyleDeclaration,
    );
    const outer = box();
    const fn = watch(box(outer));
    outer.setAttribute('style', 'width: 1px; color-scheme: light');
    await tick();
    expect(fn).toHaveBeenCalledTimes(1);
    outer.setAttribute('data-open', '1');
    await tick();
    expect(fn).toHaveBeenCalledTimes(1);
    scheme = 'light';
    outer.setAttribute('data-mode', 'day');
    await tick();
    expect(fn).toHaveBeenCalledTimes(2);
  });

  it('many canvases on a page: one watcher, and at a switch each step for all of them before the next', async () => {
    const made = { observers: 0, live: 0, queries: 0 };
    const Real = MutationObserver;
    vi.stubGlobal(
      'MutationObserver',
      class extends Real {
        constructor(fn: MutationCallback) {
          super(fn);
          made.observers++;
          made.live++;
        }
        override disconnect() {
          super.disconnect();
          made.live--;
        }
      },
    );
    vi.stubGlobal('matchMedia', () => ({
      matches: false,
      addEventListener: () => void made.queries++,
      removeEventListener: () => void made.queries--,
    }));
    const steps: string[] = [];
    const step = (s: string) => void (steps.at(-1) !== s && steps.push(s));
    const append = Element.prototype.append;
    vi.spyOn(Element.prototype, 'append').mockImplementation(function (this: Element, ...n) {
      if ((n[0] as Element).tagName === 'SPAN') step('put in');
      append.apply(this, n);
    });
    vi.spyOn(window, 'getComputedStyle').mockImplementation(() => {
      step('read');
      return {
        getPropertyValue: () => 'light-dark(red, blue)',
        color: 'rgb(1, 2, 3)',
      } as unknown as CSSStyleDeclaration;
    });
    const told: number[] = [];
    const ends = Array.from({ length: 20 }, (_, i) =>
      watchTokens(box(), ['--a', '--b'], (t) => {
        step('told');
        expect(t.colors['--b']).toEqual([0x010203, 1]);
        told.push(i);
      }),
    );
    expect(made).toEqual({ observers: 1, live: 1, queries: 3 });
    steps.length = 0;
    page.setAttribute('data-msui-theme', 'dark');
    await tick();
    expect(told).toHaveLength(20);
    expect(steps).toEqual(['read', 'put in', 'read', 'told']);
    // it goes with its last user
    for (const end of ends.slice(1)) end();
    expect(made.live).toBe(1);
    ends[0]();
    expect(made).toEqual({ observers: 1, live: 0, queries: 0 });
  });

  it('one that throws keeps none of the others from being told, and its error is not lost', () => {
    const queries: EventTarget[] = [];
    vi.stubGlobal('matchMedia', () => {
      const t = Object.assign(new EventTarget(), { matches: false });
      queries.push(t);
      return t;
    });
    const thrown = vi.fn();
    vi.stubGlobal('reportError', thrown);
    stops.push(
      watchTheme(box(), () => {
        throw new Error('mine');
      }),
    );
    const fn = watch(box());
    queries[0].dispatchEvent(new Event('change'));
    expect(fn).toHaveBeenCalledTimes(1);
    expect(thrown).toHaveBeenCalledTimes(1);
  });

  it('started on an element out of the page, tells when it is in it, once', () => {
    let sized = () => {};
    const ended = vi.fn();
    vi.stubGlobal(
      'ResizeObserver',
      class {
        constructor(fn: () => void) {
          sized = fn;
        }
        observe() {}
        unobserve() {}
        disconnect() {
          ended();
        }
      },
    );
    const el = document.createElement('div');
    const fn = watch(el);
    sized();
    expect(fn).not.toHaveBeenCalled();
    document.body.append(el);
    // its first box, before it is painted
    sized();
    expect(fn).toHaveBeenCalledTimes(1);
    expect(ended).toHaveBeenCalledTimes(1);
  });

  it('stopped, it tells nothing', async () => {
    const el = box();
    const fn = vi.fn();
    const stop = watchTheme(el, fn);
    themeChanged();
    stop();
    page.setAttribute('data-msui-theme', 'dark');
    await tick();
    expect(fn).not.toHaveBeenCalled();
  });

  it('in a scope: paused with it, told once as it resumes, ended with it', async () => {
    const fn = vi.fn();
    const scope = new ViewScope();
    const dispose = render(
      () => {
        const el = document.createElement('div');
        onThemeChange(el, fn);
        return el;
      },
      box(),
      scope,
    );
    scope.setActive(false);
    page.setAttribute('data-msui-theme', 'dark');
    await tick();
    expect(fn).not.toHaveBeenCalled();
    scope.setActive(true);
    expect(fn).toHaveBeenCalledTimes(1);
    page.setAttribute('data-msui-theme', 'light');
    await tick();
    expect(fn).toHaveBeenCalledTimes(2);
    dispose();
    page.setAttribute('data-msui-theme', 'dark');
    await tick();
    expect(fn).toHaveBeenCalledTimes(2);
  });
});
