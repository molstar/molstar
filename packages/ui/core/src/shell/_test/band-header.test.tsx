/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A band's header (shell §2.1, A band's header): one 28 px line, the icon and name, its words, its controls, the edge's
// bands as one menu, its fold (to the header line) and its close (hidden in place, the focus named); over a dark stage
// the surface's tone and ink.

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it } from 'vitest';
import { flush, render } from '../../dom/index.js';
import { HeadersDemo } from '../_stories/band-headers.js';
import { edgeMenu } from '../band-view.js';
import type { ShellModel, ShellOptions, ShellViewDef } from '../shell-model.js';
import { key, type Mounted, mountShell, probeView } from './fixture.js';

let m: Mounted | undefined;
afterEach(() => {
  m?.dispose();
  m = undefined;
  for (const el of document.querySelectorAll('[role="menu"]')) el.remove();
});

const words = new State('3 rows');

function headed(id: string, extra: Partial<ShellViewDef> = {}) {
  return probeView(id, {
    region: { size: 40 },
    moves: true,
    band: {
      header: {
        subtitle: id === 'one' ? words : undefined,
        controls: () => (
          <button type="button" data-own={id}>
            Sort
          </button>
        ),
      },
    },
    ...extra,
  });
}

function mountHeaded(options: ShellOptions = {}): Mounted {
  m = mountShell(
    [headed('one'), headed('two'), headed('three'), headed('later', { home: 'band' }), probeView('notes')],
    { moves: 'all', ...options },
  );
  m.shell.setArea(800, 600);
  for (const id of ['one', 'two', 'three']) m.shell.place(id, 'band', 'top');
  flush();
  return m;
}

const band = (m: Mounted, ref: string) => m.q<HTMLElement>(`[data-band="${ref}"]`)!;
const head = (m: Mounted, ref: string) => band(m, ref).querySelector<HTMLElement>('[data-band-header]')!;
const button = (m: Mounted, ref: string, part: string) =>
  head(m, ref).querySelector<HTMLButtonElement>(`[${part}] button`)!;
const rows = () => [...document.querySelectorAll<HTMLElement>('[role^="menuitem"]')];
/**
 * A key on a focused button, as a browser does: the keydown first (a handler may take it), then, unless taken, the
 * button's activation (Enter and Space press it).
 */
function press(el: HTMLButtonElement, k: 'Enter' | ' '): void {
  el.focus();
  const e = key(el, k);
  if (!e.defaultPrevented) el.click();
  flush();
}

describe('a band’s header', () => {
  it('is one line over its body: the icon and name, its words (a state), its controls; no end chrome', () => {
    const m = mountHeaded();
    const h = head(m, 'one');
    expect(h.querySelector('svg')).not.toBeNull();
    expect(h.textContent).toContain('One');
    expect(h.querySelector('[data-band-subtitle]')!.textContent).toBe('3 rows');
    words.set('4 rows');
    flush();
    expect(h.querySelector('[data-band-subtitle]')!.textContent).toBe('4 rows');
    expect(head(m, 'two').querySelector('[data-band-subtitle]')).toBeNull();
    expect(h.querySelector('[data-own="one"]')).not.toBeNull();
    // the header first, then the body; no end chrome (its fold is the header's)
    expect(band(m, 'one').firstElementChild).toBe(h);
    expect(band(m, 'one').querySelector('[data-band-end]')).toBeNull();
    expect(band(m, 'one').hasAttribute('data-header')).toBe(true);
    // its size is its content's and the header's line
    expect(m.shell.bands.boxOf('one')!.size).toBe(40 + 28);
  });

  it('folds to its header line: the body away, no corner button; unfolds from it', () => {
    const m = mountHeaded();
    const fold = button(m, 'one', 'data-band-fold');
    expect(fold.getAttribute('aria-label')).toBe('Fold One');
    expect(fold.getAttribute('aria-expanded')).toBe('true');
    fold.click();
    flush();
    expect(m.shell.bands.boxOf('one')).toMatchObject({ size: 28, folded: true });
    expect(band(m, 'one').hidden).toBe(false);
    // the body kept but hidden (`display: none` on an element around it)
    const hiddenBody = () => {
      for (let e = m.q<HTMLElement>('[data-probe="one"]'); e && !e.matches('[data-band]'); e = e.parentElement)
        if (e.style.display === 'none') return true;
      return false;
    };
    expect(hiddenBody()).toBe(true);
    expect(m.shell.bands.folded()).toEqual([]);
    expect(m.qa('[data-band-stack] [data-band-fold="unfold"]')).toEqual([]);
    expect(fold.getAttribute('aria-label')).toBe('Unfold One');
    expect(fold.getAttribute('aria-expanded')).toBe('false');
    fold.click();
    flush();
    expect(m.shell.bands.boxOf('one')).toMatchObject({ size: 68 });
    expect(hiddenBody()).toBe(false);
    expect(m.shell.bands.boxOf('one')!.folded).toBeUndefined();
  });

  it('folded with the focus in its body: the focus on its header’s fold', () => {
    const m = mountHeaded();
    const input = band(m, 'two').querySelector<HTMLElement>('[data-input="two"]')!;
    input.focus();
    m.shell.bands.fold('two', true);
    flush();
    expect(document.activeElement).toBe(button(m, 'two', 'data-band-fold'));
  });

  it('lists the edge’s bands in one menu, ticked while open; a row folds or opens one', () => {
    const m = mountHeaded();
    m.shell.bands.fold('two', true);
    flush();
    const edges = button(m, 'one', 'data-band-edges');
    expect(edges.getAttribute('aria-label')).toBe('Bands at the top');
    expect(edges.getAttribute('aria-haspopup')).toBe('menu');
    edges.click();
    flush();
    // the bands there, and a view whose home is a band that may lie there; never the column's view
    expect(rows().map((r) => [r.textContent?.trim(), r.getAttribute('aria-checked')])).toEqual([
      ['One', 'true'],
      ['Two', 'false'],
      ['Three', 'true'],
      ['Later', 'false'],
    ]);
    rows()[1].click();
    flush();
    expect(m.shell.bands.of('two')!.folded).toBeUndefined();
    edgeMenu(m.shell, 'top')[0].run!();
    expect(m.shell.bands.of('one')!.folded).toBe(true);
    edgeMenu(m.shell, 'top')[3].run!();
    expect(m.shell.bands.of('later')!.edge).toBe('top');
    // a hidden one comes back
    m.shell.close('three');
    expect(edgeMenu(m.shell, 'top')[2].on).toBe(false);
    edgeMenu(m.shell, 'top')[2].run!();
    expect(m.shell.shows('three')).toBe(true);
  });

  it('closes from the keyboard: hidden in place; the focus to the next header in the stack, else the previous, else the main area', () => {
    const m = mountHeaded();
    // the middle of three: the next one (three)
    const close = button(m, 'two', 'data-band-close');
    expect(close.getAttribute('aria-label')).toBe('Close Two');
    press(close, 'Enter');
    expect(m.shell.layout.value.hidden).toContain('two');
    expect(m.shell.bands.of('two')).toBeDefined();
    expect(document.activeElement).toBe(button(m, 'three', 'data-band-edges'));
    // the last of the stack: the one before it
    press(button(m, 'three', 'data-band-close'), ' ');
    expect(document.activeElement).toBe(button(m, 'one', 'data-band-edges'));
    // none left: the main area
    press(button(m, 'one', 'data-band-close'), 'Enter');
    expect(document.activeElement).toBe(m.main());
  });

  it('folded, has no resize bar (its kept size stays); open, never resizes below its header line', () => {
    const m = mountHeaded();
    m.shell.bands.setSize('one', 90);
    flush();
    const bar = band(m, 'one').querySelector<HTMLElement>('[data-band-resize]')!;
    expect(bar.getAttribute('aria-valuemin')).toBe('28');
    m.shell.bands.fold('one', true);
    flush();
    expect(bar.hidden).toBe(true);
    key(bar, 'ArrowDown');
    key(bar, 'ArrowUp', { shiftKey: true });
    expect(m.shell.bands.of('one')!.size).toBe(90);
    m.shell.bands.fold('one', false);
    flush();
    expect(bar.hidden).toBe(false);
    m.shell.bands.setSize('one', 10);
    expect(m.shell.bands.boxOf('one')!.size).toBe(28);
  });

  it('a row of the edge’s menu that shows a hidden, folded band and unfolds it is one undo step', () => {
    const m = mountHeaded();
    m.shell.bands.fold('two', true);
    m.shell.close('two');
    const before = m.shell.layout.value;
    edgeMenu(m.shell, 'top')[1].run!();
    expect(m.shell.shows('two')).toBe(true);
    expect(m.shell.bands.of('two')!.folded).toBeUndefined();
    expect(m.shell.undoLayout()).toBe(true);
    expect(m.shell.layout.value.hidden).toEqual(before.hidden);
    expect(m.shell.bands.of('two')!.folded).toBe(true);
  });

  it('opens its band menu with Shift+F10 from its header', () => {
    const m = mountHeaded();
    const fold = button(m, 'one', 'data-band-fold');
    fold.focus();
    key(fold, 'F10', { shiftKey: true });
    expect(rows().map((r) => r.textContent?.trim())).toEqual(expect.arrayContaining(['Over the content', 'Hide']));
  });

  it('with a cap, the edge’s menu opens a folded one and folds the oldest', () => {
    const m = mountHeaded({ band: { maxOpen: { top: 2 } } });
    expect(m.shell.bands.of('one')!.folded).toBe(true);
    edgeMenu(m.shell, 'top')[0].run!();
    expect(m.shell.bands.of('one')!.folded).toBeUndefined();
    expect(m.shell.bands.of('two')!.folded).toBe(true);
    flush();
    expect(m.shell.bands.boxOf('two')).toMatchObject({ size: 28, folded: true });
  });
});

describe('over a dark stage', () => {
  const css = readFileSync(path.resolve(import.meta.dirname, '..', '_generated/bands.module.css.ts'), 'utf8');
  it('a band with a header keeps the surface’s tone and ink, over the content or pushing it', () => {
    const at = css.indexOf('.msui-shell-bands-band[data-header],');
    const rule = css.slice(at, css.indexOf('}', at));
    expect(rule).toContain('.msui-shell-bands-band[data-header][data-mode="push"]');
    expect(rule).toContain('--msui-band-ground: var(--msui-surface)');
    expect(rule).toContain('color: var(--msui-text)');
  });
});

describe('the Headers story', () => {
  it('three tracks at the top, a cap of two: the first folded to its header; its menu opens it and folds the oldest', () => {
    let shell!: ShellModel;
    const container = document.createElement('div');
    container.className = 'msui-root';
    document.body.append(container);
    const dispose = render(() => <HeadersDemo setup={(s) => (shell = s)} />, container);
    flush();
    try {
      const heads = [...container.querySelectorAll('[data-band-header]')].map((h) => h.textContent);
      expect(heads.map((t) => t?.slice(0, t.indexOf('rows') + 4))).toEqual([
        'Marks2 rows',
        'Ranges2 rows',
        'Levels2 rows',
      ]);
      expect(shell.bands.boxOf('marks')).toMatchObject({ folded: true, size: 28 });
      container.querySelector<HTMLButtonElement>('[data-band="marks"] [data-band-edges] button')!.click();
      flush();
      rows()[0].click();
      flush();
      expect(shell.bands.boxOf('marks')!.folded).toBeUndefined();
      expect(shell.bands.boxOf('ranges')).toMatchObject({ folded: true });
      // its own control: Add a row grows its words
      container.querySelector<HTMLButtonElement>('[data-add-row="marks"]')!.click();
      flush();
      expect(container.querySelector('[data-band="marks"] [data-band-subtitle]')!.textContent).toBe('3 rows');
    } finally {
      dispose();
      container.remove();
    }
  });
});
