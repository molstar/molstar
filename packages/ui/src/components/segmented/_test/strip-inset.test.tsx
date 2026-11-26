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
import { ViewStack } from '../../../shell/view-frame.js';
import { ActionFooter } from '../../action-footer/action-footer.js';
import { Swatches } from '../../swatches/swatches.js';
import { Segmented } from '../segmented.js';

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
    for (const file of [
      'shell/_generated/view.module.css.ts',
      'components/expandable/_generated/expandable.module.css.ts',
    ]) {
      const css = generated(file);
      expect(rule(css, '> [data-strip]'), file).toContain('padding-inline: var(--msui-inner)');
    }
  });

  it('a strip that does not fit wraps as an even grid (styles §5): one width, the widest content’s, a last line on the columns', () => {
    const css = generated('components/segmented/_generated/segmented.module.css.ts');
    const well = rule(css, '.msui-segmented-well {');
    expect(well).toContain('display: grid');
    // as many columns as fit, each at least the measured widest content, never past the strip (min 100%), sharing it
    expect(well.replace(/\s+/g, ' ')).toContain(
      'repeat(auto-fit, minmax(min(max(var(--msui-segmented-height), var(--msui-segmented-min)), 100%), 1fr))',
    );
    const segment = rule(css, '.msui-segmented-segment {');
    // no flex share and no half-width cap: the grid's columns decide, so a lone last segment keeps its column
    expect(segment).not.toMatch(/flex: 1/);
    expect(segment).not.toContain('max-width: 50%');
  });

  it('the widest segment’s content is measured into the well (`evenColumns`, as `Choices`)', () => {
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
              { value: 'b', label: 'Molecular surface' },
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
    render(() => <ActionFooter label="Add" secondary={{ label: 'Measure on the canvas', onClick() {} }} />, box);
    flush();
    const button = box.querySelector<HTMLElement>('.msui-action-footer-secondary')!;
    expect(button.querySelector('.msui-action-footer-secondaryLabel')?.textContent).toBe('Measure on the canvas');
  });
});
