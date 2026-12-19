/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { CutSlack, CutText, cutMiddle } from '../../components/cut-text/cut-text.js';
import { DomHost, flush, render } from '../../dom/index.js';
import { forgetFonts, measureText, useMeasureContext } from '../measure.js';

// Cut text (styles §10, A middle cut), headless: measured by the per-size average advance (no canvas in jsdom).

afterEach(() => {
  document.body.innerHTML = '';
});

const Name = '1,204 atoms in chain A of model 1 of entry 7xyz';
/** The width (px) of `n` characters at `sm`, headless, with the slack. */
const chars = (n: number) => measureText('x'.repeat(n), 'sm') + CutSlack;

describe('cutMiddle', () => {
  it('whole when it fits; else its head and its tail around "…", the head kept up to `keep`, at three widths', () => {
    expect(cutMiddle(Name, chars(Name.length))).toBe(Name);
    // 21 characters with the "…": half each side, the count's five inside the head
    const wide = cutMiddle(Name, chars(21), 'sm', 5);
    expect(wide).toBe('1,204 atom…entry 7xyz');
    expect([...wide].length).toBe(21);
    const middle = cutMiddle(Name, chars(13), 'sm', 5);
    expect(middle).toBe('1,204 …y 7xyz');
    expect(middle.startsWith('1,204')).toBe(true);
    expect(middle.endsWith('7xyz')).toBe(true);
    // narrower than the count: the head alone, the count cut no further than the room
    const narrow = cutMiddle(Name, chars(6), 'sm', 5);
    expect(narrow).toBe('1,204…');
  });

  it('whole in a box exactly as wide as the text (its box follows its whole text), cut a slack narrower', () => {
    const exact = measureText(Name, 'sm');
    expect(cutMiddle(Name, exact)).toBe(Name);
    expect(cutMiddle(Name, exact - CutSlack)).not.toBe(Name);
  });

  it('no `keep`: the head and the tail in turn, the head first', () => {
    expect(cutMiddle('abcdefghijklmnop', chars(8))).toBe('abcd…nop');
    expect(cutMiddle('abcdefghijklmnop', chars(1))).toBe('…');
  });
});

describe('CutText', () => {
  it('a middle cut drawn over its whole text: the whole its own (a reader’s, the tip’s), the cut in `data-cut`', () => {
    const width = new State(chars(13));
    const text = new State(Name);
    const host = document.createElement('div');
    document.body.append(host);
    const dispose = render(() => <CutText text={text} cut="middle" keep={5} width={width} />, host);
    flush();
    const el = host.firstElementChild as HTMLElement;
    expect(el.textContent).toBe(Name);
    expect(el.hasAttribute('data-tip-overflow')).toBe(true);
    expect(el.dataset.cut).toBe('1,204 …y 7xyz');
    width.set(chars(Name.length));
    flush();
    expect(el.hasAttribute('data-cut')).toBe(false);
    text.set('A short name');
    width.set(chars(6));
    flush();
    expect(el.textContent).toBe('A short name');
    // its head kept up to `keep` before the tail takes any
    expect(el.dataset.cut).toBe('A sho…');
    dispose();
  });

  it('an end cut is its text alone (CSS’s ellipsis); a part of its host’s tip when asked', () => {
    const host = document.createElement('div');
    document.body.append(host);
    const dispose = render(() => <CutText text="Whole words" part />, host);
    const el = host.firstElementChild as HTMLElement;
    expect(el.textContent).toBe('Whole words');
    expect(el.hasAttribute('data-tip-part')).toBe(true);
    expect(el.hasAttribute('data-tip-overflow')).toBe(false);
    expect(el.hasAttribute('data-cut')).toBe(false);
    dispose();
  });
});

describe('measured where it is drawn, cut once a settled width', () => {
  /** A context counting what it measures (a character 10 px) and with what font. */
  function counting() {
    const seen: { text: string; font: string }[] = [];
    const ctx = {
      font: '',
      measureText(text: string) {
        seen.push({ text, font: ctx.font });
        return { width: 10 * [...text].length } as TextMetrics;
      },
    };
    return { seen, restore: useMeasureContext(ctx) };
  }

  it('its theme root’s type tokens, read again once forgotten (a layout write)', () => {
    const { seen, restore } = counting();
    const theme = document.createElement('div');
    theme.setAttribute('data-msui-theme', 'light');
    theme.style.setProperty('--msui-text-sm', '13px');
    theme.style.setProperty('--msui-font-sans', 'Face');
    const inside = document.createElement('span');
    theme.append(inside);
    document.body.append(theme);
    measureText('a', 'sm', inside);
    expect(seen.at(-1)!.font).toBe('13px Face');
    theme.style.setProperty('--msui-text-sm', '15px');
    measureText('b', 'sm', inside);
    expect(seen.at(-1)!.font).toBe('13px Face');
    forgetFonts(inside);
    measureText('c', 'sm', inside);
    expect(seen.at(-1)!.font).toBe('15px Face');
    restore();
  });

  it('a resize frame cuts once; the same width again, or one within the slack, cuts nothing', () => {
    const { seen, restore } = counting();
    let tick: ((t: number) => void) | undefined;
    vi.spyOn(DomHost, 'requestAnimationFrame').mockImplementation((f) => {
      tick = f;
    });
    const frame = () => {
      const f = tick;
      tick = undefined;
      f?.(0);
      flush();
    };
    let observed: ResizeObserverCallback | undefined;
    vi.stubGlobal(
      'ResizeObserver',
      class {
        constructor(fn: ResizeObserverCallback) {
          observed = fn;
        }
        observe() {}
        disconnect() {}
      },
    );
    const resize = (width: number) =>
      observed!([{ contentRect: { width } } as ResizeObserverEntry], {} as ResizeObserver);
    const host = document.createElement('div');
    document.body.append(host);
    const dispose = render(() => <CutText text={Name} cut="middle" />, host);
    flush();
    const el = host.firstElementChild as HTMLElement;
    // a drag's frame: three resizes, one cut at the last width
    resize(300);
    resize(200);
    resize(130);
    expect(seen).toHaveLength(0);
    frame();
    const once = seen.length;
    expect(once).toBeGreaterThan(1);
    expect(el.dataset.cut).toBe('1,204 … 7xyz');
    resize(130);
    frame();
    resize(130.5);
    frame();
    expect(seen).toHaveLength(once);
    resize(160);
    frame();
    expect(seen.length).toBeGreaterThan(once);
    dispose();
    restore();
  });
});
