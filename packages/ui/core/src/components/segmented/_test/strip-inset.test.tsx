/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A section's body is one inset (styles §8.3): strips (`data-strip`) take the forms' inset in a stack and in a
// section's body, and a strip that does not fit wraps. jsdom lays nothing out: the rules are held as text, the markers
// as elements.

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { afterEach, describe, expect, it } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { ViewStack } from '../../view/blocks.js';
import { applyGeneratedSheet } from '../../../testing/sheet.js';
import { Expandable } from '../../expandable/expandable.js';
import { ActionFooter } from '../../action-footer/action-footer.js';
import { ActionToolbar } from '../../button/button.js';
import { Swatches } from '../../swatches/swatches.js';
import { Segmented } from '../segmented.js';
import { selectLoader } from '../select-load.js';

afterEach(() => {
  document.body.innerHTML = '';
});

const generated = (...p: string[]) => readFileSync(path.resolve(import.meta.dirname, '../../..', ...p), 'utf8');
/** The declarations of the first rule whose selector contains `selector`. */
const rule = (css: string, selector: string) => {
  const at = css.indexOf(selector);
  expect(at, selector).toBeGreaterThanOrEqual(0);
  return css.slice(css.indexOf('{', at), css.indexOf('}', at));
};

describe('a section’s body is one inset', () => {
  it('Segmented and Swatches are strips: `data-strip` on the root, a direct child of the stack', () => {
    const box = document.createElement('div');
    document.body.append(box);
    render(
      () => (
        <ViewStack>
          <Segmented options={[{ value: 'a', label: 'A' }]} value="a" label="Kind" />
          <Swatches options={[{ value: 1, label: 'One', colors: ['#fff'] }]} value={1} />
        </ViewStack>
      ),
      box,
    );
    flush();
    const stack = box.firstElementChild!;
    expect([...stack.children].map((c) => c.hasAttribute('data-strip'))).toEqual([true, true]);
  });

  it('a stack and a section’s body pad a strip by the forms’ inset', () => {
    const removes = [
      'components/view/_generated/blocks.module.css.ts',
      'components/expandable/_generated/expandable.module.css.ts',
    ].map((file) => applyGeneratedSheet(path.resolve(import.meta.dirname, '../../..', file)));
    try {
      const strip = (parent: Element) => parent.querySelector<HTMLElement>(':scope > [data-strip]')!;
      const padding = (el: HTMLElement) => getComputedStyle(el).getPropertyValue('padding-inline');
      const box = document.createElement('div');
      document.body.append(box);
      render(
        () => (
          <>
            <ViewStack>
              <Segmented options={[{ value: 'a', label: 'A' }]} value="a" label="Kind" />
            </ViewStack>
            <Expandable title="Kind" open>
              {() => <Segmented options={[{ value: 'a', label: 'A' }]} value="a" label="Kind" />}
            </Expandable>
          </>
        ),
        box,
      );
      flush();
      const stack = box.querySelector('[class*="view-blocks-stack"]')!;
      const body = box.querySelector('[class*="expandable-body"]')!;
      expect(padding(strip(stack))).toBe('var(--msui-inner)');
      expect(padding(strip(body))).toBe('var(--msui-inner)');
    } finally {
      for (const remove of removes) remove();
    }
  });

  it('a strip is one line of even segments; where it does not fit (`data-narrow`) a select takes its place (styles §5)', () => {
    const css = generated('components/segmented/_generated/segmented.module.css.ts');
    const well = rule(css, '\n.msui-segmented-well {').replace(/\s+/g, ' ');
    expect(well).toContain('display: grid');
    // one line by default: a strip whose width is its content's (a row's item, a corner) is that line
    expect(well).toContain('grid-auto-flow: column');
    expect(well).toContain('grid-auto-columns: minmax(var(--msui-segmented-column), 1fr)');
    // narrow: the well keeps its place hidden and without height, the select is shown in its cell
    expect(css).not.toContain('data-wrap');
    const remove = applyGeneratedSheet(
      path.resolve(import.meta.dirname, '../../..', 'components/segmented/_generated/segmented.module.css.ts'),
    );
    try {
      const box = document.createElement('div');
      document.body.append(box);
      render(() => <Segmented options={[{ value: 'a', label: 'A' }]} value="a" label="Kind" />, box);
      flush();
      const strip = box.querySelector<HTMLElement>('[data-strip]')!;
      const shown = box.querySelector<HTMLElement>('[class*="segmented-well"]')!;
      expect(getComputedStyle(shown).visibility).not.toBe('hidden');
      strip.setAttribute('data-narrow', '');
      expect(getComputedStyle(shown).visibility).toBe('hidden');
    } finally {
      remove();
    }
    const segment = rule(css, '.msui-segmented-segment {');
    expect(segment).not.toMatch(/flex: 1/);
    expect(segment).not.toContain('max-width: 50%');
  });

  it('the widest segment’s content is measured into the well (`evenColumns`, as `Choices`)', async () => {
    await selectLoader.load();
    const box = document.createElement('div');
    document.body.append(box);
    const observed: Element[] = [];
    const callbacks: ResizeObserverCallback[] = [];
    const Was = globalThis.ResizeObserver;
    globalThis.ResizeObserver = class {
      constructor(fn: ResizeObserverCallback) {
        callbacks.push(fn);
      }
      observe(el: Element) {
        observed.push(el);
      }
      unobserve() {}
      disconnect() {}
    } as unknown as typeof ResizeObserver;
    try {
      render(
        () => (
          <Segmented
            options={[
              { value: 'a', label: 'A' },
              { value: 'b', label: 'Smooth surface' },
            ]}
            value="a"
          />
        ),
        box,
      );
      flush();
      const well = box.querySelector<HTMLElement>('[role="radiogroup"]')!;
      expect(observed).toContain(well);
      const contents = [...well.querySelectorAll<HTMLElement>('[role="radio"] > span')];
      expect(contents).toHaveLength(2);
      contents[0].getBoundingClientRect = () => ({ width: 10 }) as DOMRect;
      contents[1].getBoundingClientRect = () => ({ width: 120.4 }) as DOMRect;
      for (const fn of callbacks) fn([], {} as ResizeObserver);
      // the widest content, rounded up, plus the padding jsdom reads as none
      expect(well.style.getPropertyValue('--msui-segmented-min')).toBe('121px');
      // the line (2 × 121) past the strip's width makes it narrow; room again makes it a strip again
      const strip = well.parentElement!;
      const frame = () => new Promise((r) => setTimeout(r, 50));
      Object.defineProperty(well, 'clientWidth', { configurable: true, value: 200 });
      for (const fn of callbacks) fn([], {} as ResizeObserver);
      await frame();
      expect(strip.hasAttribute('data-narrow')).toBe(true);
      Object.defineProperty(well, 'clientWidth', { configurable: true, value: 260 });
      for (const fn of callbacks) fn([], {} as ResizeObserver);
      await frame();
      expect(strip.hasAttribute('data-narrow')).toBe(false);
    } finally {
      globalThis.ResizeObserver = Was;
    }
  });

  it('the footer’s lesser action gives way (an ellipsis), so the footer ends on the inset', () => {
    const css = generated('components/action-footer/_generated/action-footer.module.css.ts');
    const secondary = rule(css, '.msui-action-footer-secondary {');
    expect(secondary).toMatch(/flex: 0 (?:1 )?auto/);
    expect(secondary).toContain('min-width: 0');
    // the label's ellipsis is on the component's own label class, whatever element the label renders as
    const label = rule(css, '.msui-action-footer-secondaryLabel {');
    expect(label).toContain('text-overflow: ellipsis');
    expect(label).toContain('overflow: hidden');
    const box = document.createElement('div');
    document.body.append(box);
    render(
      () => (
        <ActionFooter action={{ label: 'Add', run() {} }} secondary={{ label: 'Measure on the canvas', run() {} }} />
      ),
      box,
    );
    flush();
    const button = box.querySelector<HTMLElement>('.msui-action-footer-secondary')!;
    expect(button.querySelector('.msui-action-footer-secondaryLabel')?.textContent).toBe('Measure on the canvas');
  });
});

describe('one icon-strip size', () => {
  it('Clipping’s Cut (a Segmented lg) and Measure’s kinds (an ActionToolbar strip): cells a header high, large icons', () => {
    const box = document.createElement('div');
    document.body.append(box);
    render(
      () => (
        <ViewStack>
          <Segmented
            options={[{ value: 'plane', label: 'Plane', icon: 'square' }]}
            value="plane"
            label="Cut"
            iconOnly
            size="lg"
          />
          <ActionToolbar
            label="Measure"
            strip
            actions={[{ id: 'distance', label: 'Distance', icon: 'ruler', run: () => {} }]}
          />
        </ViewStack>
      ),
      box,
    );
    flush();
    expect(box.querySelector('[data-size="lg"]')).not.toBeNull();
    expect(box.querySelector('[role="toolbar"][data-strip]')).not.toBeNull();
    // both from the same tokens: one size for every icon strip
    const segmented = rule(generated('components/segmented/_generated/segmented.module.css.ts'), '&[data-size="lg"]');
    const strip = generated('components/button/_generated/button.module.css.ts');
    const cell = strip.slice(strip.indexOf('[data-strip]'));
    for (const css of [segmented, cell]) {
      expect(css).toContain('var(--msui-strip-height)');
      expect(css).toContain('var(--msui-strip-icon)');
    }
    expect(generated('styles/foundations.css')).toMatch(/--msui-strip-height: var\(--msui-header\)/);
  });
});
