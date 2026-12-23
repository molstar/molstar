/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { writeCutText } from '../../components/cut-text/cut.js';
import { CutMiddle, CutSlack, cutMiddle } from '../../components/cut-text/cut-middle.js';
import { CutLine, CutText } from '../../components/cut-text/cut-text.js';
import { DomHost, flush, render } from '../../dom/index.js';
import { cutWords } from '../cut.js';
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
    const dispose = render(() => <CutMiddle text={text} keep={5} width={width} />, host);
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

  it('a middle cut is measured again when a font has loaded', () => {
    let advance = 10;
    const ctx = { font: '', measureText: (t: string) => ({ width: advance * [...t].length }) as TextMetrics };
    const restore = useMeasureContext(ctx);
    const fonts = new EventTarget();
    Object.defineProperty(document, 'fonts', { configurable: true, value: fonts });
    const host = document.createElement('div');
    document.body.append(host);
    const dispose = render(() => <CutMiddle text="abcdefghij" width={new State(100)} />, host);
    flush();
    const el = host.firstElementChild as HTMLElement;
    expect(el.dataset.cut).toBeUndefined();
    advance = 20;
    fonts.dispatchEvent(new Event('loadingdone'));
    flush();
    expect(el.dataset.cut).toBe('ab…j');
    dispose();
    restore();
    Reflect.deleteProperty(document, 'fonts');
  });

  it('a middle cut takes whole characters', () => {
    const family = '👩‍👩‍👧‍👦';
    expect(cutMiddle(family.repeat(6), chars(6))).toBe(`${family}…${family}`);
  });

  it('an end cut measures nothing and listens to nothing: its whole text, where it may be cut beside it', () => {
    const measure = vi.fn(() => ({ width: 0 }) as TextMetrics);
    const restore = useMeasureContext({ font: '', measureText: measure });
    const Observer = vi.fn();
    vi.stubGlobal('ResizeObserver', Observer);
    const text = new State('Whole words');
    const host = document.createElement('div');
    document.body.append(host);
    const dispose = render(() => <CutText text={text} />, host);
    flush();
    const el = host.firstElementChild as HTMLElement;
    const whole = el.firstElementChild;
    expect(el.textContent).toBe('Whole words');
    expect(el.dataset.words).toBe(cutWords('Whole words'));
    text.set('Other');
    flush();
    expect(el.textContent).toBe('Other');
    expect(el.dataset.words).toBe(cutWords('Other'));
    expect(el.firstElementChild).toBe(whole);
    text.set('');
    flush();
    // nothing in it: `:empty` holds
    expect(el.childNodes).toHaveLength(0);
    expect(el.hasAttribute('data-words')).toBe(false);
    expect(measure).not.toHaveBeenCalled();
    expect(Observer).not.toHaveBeenCalled();
    dispose();
    restore();
  });

  it('a host’s own content is taken as it is', () => {
    const host = document.createElement('div');
    document.body.append(host);
    const dispose = render(() => <CutText text={<b>Bold</b>} />, host);
    const el = host.firstElementChild as HTMLElement;
    expect(el.innerHTML).toBe('<b>Bold</b>');
    expect(el.hasAttribute('data-words')).toBe(false);
    dispose();
  });

  it('a line of a name and what trails it: its tip its own, or its host’s', () => {
    const host = document.createElement('div');
    document.body.append(host);
    const dispose = render(
      () => (
        <>
          <CutLine>
            <CutText text="A name" part />
            <CutText text="after it" part trails />
          </CutLine>
          <CutLine tip={false}>
            <CutText text="A name" part />
          </CutLine>
        </>
      ),
      host,
    );
    const [own, hosts] = host.children;
    expect(own.hasAttribute('data-tip-overflow')).toBe(true);
    expect(hosts.hasAttribute('data-tip-overflow')).toBe(false);
    expect((own.children[1] as HTMLElement).dataset.words).toBe(cutWords('after it', true));
    dispose();
  });

  it('written into an element made without JSX: only what changed', () => {
    const el = document.createElement('span');
    writeCutText(el, 'A name');
    const whole = el.firstElementChild!.firstChild;
    writeCutText(el, 'Another', true);
    expect(el.firstElementChild!.firstChild).toBe(whole);
    expect(el.textContent).toBe('Another');
    expect(el.hasAttribute('data-trails')).toBe(true);
  });

  it('a part of its host’s tip when asked', () => {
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
    const dispose = render(() => <CutMiddle text={Name} />, host);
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

describe('the words drawn', () => {
  it('a word that is never cut is joined at every place, whatever its scripts', () => {
    const scripts = ['해석', 'かな', '構造', 'โปรตีน'];
    const rest = ['1CBS', 'Chain', '12'];
    for (const own of scripts)
      for (const other of rest)
        for (const word of [other + own, own + other, other + own + other]) {
          const line = cutWords(`Name ${word}`);
          const drawn = line.slice(line.indexOf('\u00a0') + 1);
          // every place in it: a joiner, or a cut that says so ("…")
          const at = [...new Intl.Segmenter().segment(word)].map((c) => c.segment);
          let i = 0;
          for (const c of at.slice(0, -1)) {
            i = drawn.indexOf(c, i) + c.length;
            // inside a run of Latin a line does not end by itself
            if (/[\u2060\u00ad]/.test(drawn[i]) || /^[A-Za-z0-9]{2}$/.test(c + drawn[i])) continue;
            expect.fail(`${word}: after ${c}`);
          }
        }
  });

  it('a separator before the first word leaves it the first: cut inside', () => {
    const inside = cutWords('Supercalifragilistic');
    expect(cutWords('– Supercalifragilistic').endsWith(inside)).toBe(true);
  });

  it('the same text again writes nothing; an absurd one is drawn by its first part, its text whole', async () => {
    const el = document.createElement('div');
    writeCutText(el, 'A name of a thing');
    const seen = new MutationObserver(() => {});
    seen.observe(el, { attributes: true, childList: true, subtree: true, characterData: true });
    writeCutText(el, 'A name of a thing');
    expect(seen.takeRecords()).toEqual([]);
    writeCutText(el, 'A name of a thing', true);
    expect(el.hasAttribute('data-trails')).toBe(true);
    const long = 'word '.repeat(20_000);
    writeCutText(el, long);
    expect(el.textContent).toBe(long);
    expect(el.dataset.words!.length).toBeLessThan(10_000);
    seen.disconnect();
  });
});
