// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { queryParams, readHostParams } from '../host-params.js';
import { backgroundOn, followBackground, pageBackground, themeBackgrounds } from '../page-background.js';

// The colors a page gives (viewer › Hosts, Values): each a color or refused by name, the page's own followed.

let el: HTMLElement;
const refused = (e: unknown) => {
  throw e;
};
beforeEach(() => {
  el = document.body.appendChild(document.createElement('div'));
});
afterEach(() => el.remove());
const read = (background: unknown) => {
  try {
    return themeBackgrounds(background as string, el).light;
  } catch (e) {
    return (e as Error).message;
  }
};

describe('what is behind an element', () => {
  afterEach(() => document.body.removeAttribute('style'));

  it('its backgrounds, each over the next, out to an opaque one', () => {
    document.body.style.backgroundColor = '#000000';
    const inner = el.appendChild(document.createElement('div'));
    expect(pageBackground(inner)).toBe(0x000000);
    el.style.backgroundColor = 'rgba(255, 255, 255, 0.5)';
    expect(pageBackground(inner)).toBe(0x808080);
    inner.style.backgroundColor = 'rgba(255, 0, 0, 0.5)';
    expect(pageBackground(inner)).toBe(0xc04040);
  });
});

describe('a background', () => {
  it('is a color: a number of one, CSS as the browser reads it (a channel past its end is its end)', () => {
    for (const [given, color] of [
      [0x102030, 0x102030],
      ['#fff', 0xffffff],
      ['#ffff', 0xffffff],
      ['rgb(22 32 43)', 0x16202b],
      ['rgb(300, 0, 0)', 0xff0000],
      ['rebeccapurple', 0x663399],
    ])
      expect(read(given), String(given)).toBe(color);
  });

  it('or refused by name, never drawn as another', () => {
    for (const given of [Number.NaN, -1, 1.5, 0x1ffffff, null, {}, 'nonsense', 'inherit', '', 'var(--none)'])
      expect(read(given), String(given)).toMatch(/^The background .* is not a color/);
    expect(read('rgb(0 0 0 / 50%)')).toContain('is not opaque');
    expect(readHostParams(queryParams('?background=inherit')).problems).toEqual([
      "background: 'inherit' is not an opaque color",
    ]);
  });

  it('the page’s own (`var()`, `currentcolor`) is read on the element, and followed', async () => {
    el.style.setProperty('--page', '#102030');
    el.style.color = 'rgb(1, 2, 3)';
    expect(read('var(--page)')).toBe(0x102030);
    expect(read('var( --none , var(--page) )')).toBe(0x102030);
    expect(read('currentColor')).toBe(0x010203);
    const told = vi.fn();
    const { stop } = followBackground({ light: 'var(--page)', dark: '#000000' }, el, told, refused);
    el.style.setProperty('--page', '#405060');
    await vi.waitFor(() => expect(told).toHaveBeenLastCalledWith({ light: 0x405060, dark: 0 }));
    // one that is no color any more: the last stays
    told.mockClear();
    el.style.removeProperty('--page');
    await new Promise((r) => setTimeout(r, 30));
    expect(told).not.toHaveBeenCalled();
    stop();
    el.style.setProperty('--page', '#708090');
    await new Promise((r) => setTimeout(r, 30));
    expect(told).not.toHaveBeenCalled();
  });

  describe('followed', () => {
    const settled = () => new Promise((r) => setTimeout(r, 40));
    let stop = () => {};
    let sheet: HTMLStyleElement;
    beforeEach(() => {
      sheet = document.head.appendChild(document.createElement('style'));
    });
    afterEach(() => {
      stop();
      sheet.remove();
      document.documentElement.removeAttribute('data-page');
    });
    const follow = (light: string) => {
      const told = vi.fn();
      const f = followBackground({ light, dark: '#000000' }, el, told, refused);
      stop = f.stop;
      return { told, read: f.read };
    };

    it('a switch of the page’s own: any attribute, on any element around it; once a frame', async () => {
      sheet.textContent = ':root { --page: #ffffff } :root[data-page="night"] { --page: #101820 }';
      const { told } = follow('var(--page)');
      document.documentElement.setAttribute('data-page', 'night');
      document.body.title = 'x';
      await vi.waitFor(() => expect(told).toHaveBeenCalledWith({ light: 0x101820, dark: 0 }));
      document.body.title = '';
      await settled();
      expect(told).toHaveBeenCalledTimes(1);
    });

    it('a variable of a variable; `currentcolor`', async () => {
      el.style.setProperty('--page', 'var(--brand)');
      document.body.style.setProperty('--brand', '#102030');
      const { told } = follow('var(--page)');
      document.body.style.setProperty('--brand', '#203040');
      await vi.waitFor(() => expect(told).toHaveBeenLastCalledWith({ light: 0x203040, dark: 0 }));
      stop();
      el.style.color = '#010203';
      const own = follow('currentcolor');
      el.style.color = '#040506';
      await vi.waitFor(() => expect(own.told).toHaveBeenLastCalledWith({ light: 0x040506, dark: 0 }));
      document.body.removeAttribute('style');
    });

    it('a move, out of a shadow root too; what is around it then', async () => {
      const [a, b] = [0, 1].map(() => document.body.appendChild(document.createElement('section')));
      b.style.setProperty('--page', '#222222');
      a.attachShadow({ mode: 'open' }).append(el);
      const { told } = follow('var(--page, #111111)');
      b.append(el);
      await vi.waitFor(() => expect(told).toHaveBeenLastCalledWith({ light: 0x222222, dark: 0 }));
      b.style.setProperty('--page', '#333333');
      await vi.waitFor(() => expect(told).toHaveBeenLastCalledWith({ light: 0x333333, dark: 0 }));
      a.remove();
      b.remove();
    });

    it('the system’s scheme', async () => {
      const heard = new Map<string, () => void>();
      vi.stubGlobal('matchMedia', (media: string) => ({
        addEventListener: (_: string, fn: () => void) => heard.set(media, fn),
        removeEventListener: () => heard.delete(media),
      }));
      sheet.textContent = ':root { --page: #ffffff }';
      const { told } = follow('var(--page)');
      sheet.textContent = ':root { --page: #000011 }';
      heard.get('(prefers-color-scheme: dark)')!();
      await vi.waitFor(() => expect(told).toHaveBeenCalledWith({ light: 0x000011, dark: 0 }));
      stop();
      expect(heard.size).toBe(0);
    });

    it('a style sheet swapped is not seen: read again when the page says', async () => {
      sheet.textContent = ':root { --page: #ffffff }';
      const { told, read } = follow('var(--page)');
      sheet.textContent = ':root { --page: #445566 }';
      await settled();
      expect(told).not.toHaveBeenCalled();
      read();
      expect(told).toHaveBeenCalledWith({ light: 0x445566, dark: 0 });
    });

    it('an element not in the page yet: the default, then the page’s at its first box; one that is none is said', async () => {
      let boxed = () => {};
      vi.stubGlobal(
        'ResizeObserver',
        class {
          constructor(fn: () => void) {
            boxed = fn;
          }
          observe() {}
          disconnect() {}
        },
      );
      el.remove();
      document.body.style.setProperty('--page', '#102030');
      for (const c of ['var(--page)', 'currentcolor', 'light-dark(#fff, #000)', 'oklch(0.5 0.1 200)'])
        expect(themeBackgrounds(c, el), c).toEqual({ light: 0xffffff, dark: 0 });
      expect(backgroundOn(el, 'var(--page)').color).toBe(0xffffff);
      const { told } = follow('var(--page)');
      document.body.append(el);
      boxed();
      await vi.waitFor(() => expect(told).toHaveBeenCalledWith({ light: 0x102030, dark: 0 }));
      stop();
      el.remove();
      const wrong = vi.fn();
      stop = followBackground('var(--none)', el, told, wrong).stop;
      document.body.append(el);
      boxed();
      await vi.waitFor(() => expect(wrong.mock.calls[0]?.[0].message).toContain('is not a color'));
      document.body.removeAttribute('style');
    });

    it('a transition: read again at its end, wherever around it that is; none elsewhere', async () => {
      sheet.textContent = ':root { --page: #ffffff }';
      const { told } = follow('var(--page)');
      sheet.textContent = ':root { --page: #223344 }';
      const other = document.body.appendChild(document.createElement('p'));
      const end = () => new Event('transitionend', { bubbles: true });
      other.dispatchEvent(end());
      await settled();
      expect(told).not.toHaveBeenCalled();
      document.body.dispatchEvent(end());
      await vi.waitFor(() => expect(told).toHaveBeenCalledWith({ light: 0x223344, dark: 0 }));
      other.remove();
    });

    it('a slotted element: what is around its slot', async () => {
      const host = document.body.appendChild(document.createElement('section'));
      const root = host.attachShadow({ mode: 'open' });
      const inside = root.appendChild(document.createElement('div'));
      inside.append(document.createElement('slot'));
      host.append(el);
      // (jsdom inherits nothing through a slot: only that it is read again)
      const { told } = follow('var(--page, #111111)');
      el.style.setProperty('--page', '#222222');
      await vi.waitFor(() => expect(told).toHaveBeenCalledTimes(1));
      sheet.textContent = '#none { }';
      const read = vi.spyOn(globalThis, 'getComputedStyle');
      inside.className = 'dark';
      await vi.waitFor(() => expect(read).toHaveBeenCalled());
      document.body.append(el);
      host.remove();
    });

    it('a color of its own: nothing is watched', () => {
      const observe = vi.spyOn(MutationObserver.prototype, 'observe');
      follow('#123456');
      expect(observe).not.toHaveBeenCalled();
    });
  });
});
