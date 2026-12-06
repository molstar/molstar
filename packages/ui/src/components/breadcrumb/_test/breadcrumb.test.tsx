/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { axeViolations } from '../../../testing/axe.js';
import { Breadcrumb, type BreadcrumbStep, cutToFit } from '../breadcrumb.js';
import { CrumbBench } from '../_stories/crumb-bench.js';

// The breadcrumb (breadcrumb §1): a nav of buttons, the last the current page, a chevron between; cut from the middle
// behind an ellipsis whose menu lists the hidden steps when it does not fit; the whole label on hover.

afterEach(() => {
  for (const m of document.querySelectorAll('[role=menu]'))
    m.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
  document.body.innerHTML = '';
});

const Path: BreadcrumbStep[] = ['Scene', 'Model 1', 'Chain A', 'Residue ALA 12', 'Atom CA'].map((label, i) => ({
  id: `s${i}`,
  label,
}));

/** The breadcrumb in a host whose `nav` is `width` px wide, a step 8 px a character plus 8, a chevron 12. */
function mount(steps: readonly BreadcrumbStep[] | State<readonly BreadcrumbStep[]>, width = 1000) {
  const go = vi.fn();
  const host = document.createElement('div');
  document.body.append(host);
  render(() => <Breadcrumb steps={steps} go={go} />, host);
  const nav = host.querySelector('nav')!;
  Object.defineProperty(nav, 'clientWidth', { configurable: true, get: () => width });
  Object.defineProperty(nav, 'scrollWidth', {
    configurable: true,
    get: () =>
      [...nav.children].reduce((w, c) => w + (c.tagName === 'BUTTON' ? 8 + 8 * (c.textContent ?? '').length : 12), 0),
  });
  const labels = () => [...nav.querySelectorAll('button')].map((b) => b.textContent);
  return { host, nav, go, labels };
}

describe('Breadcrumb', () => {
  it('a nav of buttons, the last the current page, a chevron between, the whole label on hover', async () => {
    const t = mount(Path);
    await Promise.resolve();
    expect(t.nav.getAttribute('aria-label')).toBe('Path');
    expect(t.labels()).toEqual(['Scene', 'Model 1', 'Chain A', 'Residue ALA 12', 'Atom CA']);
    const buttons = [...t.nav.querySelectorAll('button')];
    expect(buttons.map((b) => b.getAttribute('aria-current'))).toEqual([null, null, null, null, 'page']);
    expect(buttons[3].getAttribute('data-tip')).toBe('Residue ALA 12');
    expect(t.nav.querySelectorAll('[aria-hidden="true"] svg')).toHaveLength(4);
    buttons[1].click();
    expect(t.go).toHaveBeenCalledWith(Path[1]);
    expect(await axeViolations(t.host)).toBe('');
  });

  it('cut from the middle behind an ellipsis when it does not fit (a measured width), the first and last kept', async () => {
    // all of it: 5 buttons (8 + 8 × the characters) and 4 chevrons = 408 px; the ellipsis 16 px
    const t = mount(Path, 370);
    await Promise.resolve();
    expect(t.labels()).toEqual(['Scene', 'Model 1', '…', 'Residue ALA 12', 'Atom CA']);
    const more = t.nav.querySelector<HTMLElement>('[data-ellipsis]')!;
    expect(more.getAttribute('aria-label')).toBe('1 more step');
    expect(more.getAttribute('data-tip')).toBe('Chain A');
    const narrower = mount(Path, 300);
    await Promise.resolve();
    expect(narrower.labels()).toEqual(['Scene', '…', 'Residue ALA 12', 'Atom CA']);
    const tight = mount(Path, 200);
    await Promise.resolve();
    expect(tight.labels()).toEqual(['Scene', '…', 'Atom CA']);
    expect(tight.nav.querySelector('[data-ellipsis]')!.getAttribute('data-tip')).toBe(
      'Model 1 › Chain A › Residue ALA 12',
    );
  });

  it('the ellipsis’s menu lists the hidden steps; a pick goes there', async () => {
    const t = mount(Path, 200);
    await Promise.resolve();
    t.nav.querySelector<HTMLElement>('[data-ellipsis]')!.click();
    flush();
    const items = [...document.querySelectorAll<HTMLElement>('[role=menuitem]')];
    expect(items.map((i) => i.textContent)).toEqual(['Model 1', 'Chain A', 'Residue ALA 12']);
    items[1].click();
    flush();
    expect(t.go).toHaveBeenCalledWith(Path[2]);
  });

  it('follows a path that changes, fitted again', async () => {
    const steps = new State<readonly BreadcrumbStep[]>(Path.slice(0, 2));
    const t = mount(steps, 200);
    await Promise.resolve();
    expect(t.labels()).toEqual(['Scene', 'Model 1']);
    steps.set(Path);
    flush();
    expect(t.labels()).toEqual(['Scene', '…', 'Atom CA']);
  });

  it('cutToFit grows the hidden run around the middle, one step at a time', () => {
    const tried: string[] = [];
    const cut = cutToFit(7, (c) => {
      tried.push(`${c.from}+${c.n}`);
      return c.n >= 3;
    });
    expect(tried).toEqual(['0+0', '3+1', '2+2', '2+3']);
    expect(cut).toEqual({ from: 2, n: 3 });
    expect(cutToFit(2, () => false)).toEqual({ from: 0, n: 0 });
  });

  it('the story: ⌥↑ and ⌥↓ through the manager’s keymap widen and narrow the path it shows', async () => {
    const host = document.createElement('div');
    document.body.append(host);
    render(() => <CrumbBench width={560} />, host);
    const bench = host.firstElementChild as HTMLElement;
    const steps = () => [...host.querySelectorAll('nav button')].map((b) => b.textContent);
    const key = async (k: string) => {
      bench.dispatchEvent(new KeyboardEvent('keydown', { key: k, altKey: true, bubbles: true, cancelable: true }));
      await Promise.resolve();
      flush();
    };
    await Promise.resolve();
    expect(steps().at(-1)).toBe('line 214');
    await key('ArrowUp');
    await key('ArrowUp');
    expect(steps().at(-1)).toBe('material-shaders.ts');
    expect(host.querySelector('nav [aria-current]')?.textContent).toBe('material-shaders.ts');
    await key('ArrowDown');
    expect(steps().at(-1)).toBe('function compileShader');
  });

  it('keeps the focus: a pressed step that stays keeps its element; a focused step removed gives it to the new last', async () => {
    const host = document.createElement('div');
    document.body.append(host);
    render(() => <CrumbBench width={560} />, host);
    await Promise.resolve();
    flush();
    const step = (label: string) =>
      [...host.querySelectorAll<HTMLButtonElement>('nav button')].find((b) => b.textContent === label)!;
    const steps = () => [...host.querySelectorAll('nav button')].map((b) => b.textContent);
    const press = async (b: HTMLButtonElement) => {
      // a click focuses the button (where the browser does), Enter clicks the focused one: both a press on it
      b.focus();
      b.click();
      await Promise.resolve();
      flush();
    };
    const key = async (k: string) => {
      (document.activeElement as HTMLElement).dispatchEvent(
        new KeyboardEvent('keydown', { key: k, altKey: true, bubbles: true, cancelable: true }),
      );
      await Promise.resolve();
      flush();
    };
    // a middle step pressed: the steps after it go, it stays (the same element) with the focus
    const file = step('material-shaders.ts');
    await press(file);
    expect(steps().at(-1)).toBe('material-shaders.ts');
    expect(step('material-shaders.ts')).toBe(file);
    expect(document.activeElement).toBe(file);
    // ⌥↓ then narrows from there (the key reaches the bench's keymap from the focused step)
    await key('ArrowDown');
    expect(steps().at(-1)).toBe('function compileShader');
    expect(document.activeElement).toBe(file);
    // by Enter on another step (a key's click): the same
    const folder = step('source');
    await press(folder);
    expect(steps()).toEqual(['Workspace', 'source']);
    expect(document.activeElement).toBe(folder);
    // ⌥↑ widening removes the focused last step: the focus to the new last step, never the body
    await key('ArrowUp');
    expect(steps()).toEqual(['Workspace']);
    expect(document.activeElement).toBe(step('Workspace'));
    await key('ArrowDown');
    expect(steps()).toEqual(['Workspace', 'source']);
  });

  it('a focused step that moves (the steps reordered) keeps the focus', async () => {
    const steps = new State<readonly BreadcrumbStep[]>(Path.slice(0, 3));
    const t = mount(steps);
    await Promise.resolve();
    const step = (label: string) =>
      [...t.nav.querySelectorAll<HTMLElement>('button')].find((b) => b.textContent === label)!;
    const chain = step('Chain A');
    chain.focus();
    steps.set([Path[2], Path[0], Path[1]]);
    flush();
    expect(t.labels()).toEqual(['Chain A', 'Scene', 'Model 1']);
    expect(step('Chain A')).toBe(chain);
    expect(document.activeElement).toBe(chain);
  });

  it('a step never shrinks (the overflow cuts the line), the last alone may', () => {
    const css = readFileSync(path.resolve(import.meta.dirname, '../breadcrumb.module.css'), 'utf8');
    // a selector's own top-level rule, its nested rules left out
    const rule = (sel: string) => {
      const at = css.indexOf(`\n${sel} {`);
      const body = at < 0 ? '' : css.slice(at, css.indexOf('\n}', at));
      return body.replace(/\n {2}[&.[][^{]*\{[^}]*\}/g, '');
    };
    expect(rule('.step')).toMatch(/\n {2}flex: none;/);
    expect(rule('.step')).not.toMatch(/min-width: 0/);
    expect(rule('.step:last-child')).toMatch(/flex: 0 1 auto;/);
    expect(rule('.step:last-child')).toMatch(/min-width: 0;/);
    expect(rule('.more')).toMatch(/flex: none;/);
  });

  it('fills its slot, and fits again when the slot resizes, not only itself', async () => {
    const observed: Element[] = [];
    const callbacks: ResizeObserverCallback[] = [];
    vi.stubGlobal(
      'ResizeObserver',
      class {
        constructor(fn: ResizeObserverCallback) {
          callbacks.push(fn);
        }
        observe(el: Element) {
          observed.push(el);
        }
        unobserve() {}
        disconnect() {}
      },
    );
    let width = 1000;
    const t = mount(Path, 1000);
    Object.defineProperty(t.nav, 'clientWidth', { configurable: true, get: () => width });
    await Promise.resolve();
    expect(observed).toEqual([t.nav, t.host]);
    expect(t.labels()).toHaveLength(5);
    width = 200;
    for (const fn of callbacks) fn([], {} as ResizeObserver);
    expect(t.labels()).toEqual(['Scene', '…', 'Atom CA']);
    const css = readFileSync(path.resolve(import.meta.dirname, '../breadcrumb.module.css'), 'utf8');
    const own = css.slice(css.indexOf('\n.breadcrumb {'), css.indexOf('\n}', css.indexOf('\n.breadcrumb {')));
    expect(own).toMatch(/flex: 1 1 auto;/);
    expect(own).toMatch(/min-width: 0;/);
  });
});
