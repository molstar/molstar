/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush } from '../../../../../dom/index.js';
import { MockShell, Rows } from '../frame.js';
import { ToolbarLineMock } from '../toolbar-line.js';
import { button, menuRow, mount, press, unmountAll } from './support.js';

// The ToolbarLine mock's twin: the three fits as the width changes, the options under ⋯ first, the line following the
// free rectangle, the chip kept.

beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false, addEventListener() {}, removeEventListener() {} }));
});
afterEach(unmountAll);

const shellOf = () =>
  new MockShell({
    docking: 'over',
    rail: false,
    area: { width: 1120, height: 300 },
    sizes: { left: 220 },
    views: [{ id: 'files', title: 'Files', icon: 'folder-open', body: () => <Rows rows={['a']} /> }],
    groups: [{ id: 'left', home: 'left', lower: false, views: ['files'], active: 'files' }],
  });

function slide(root: HTMLElement, width: number) {
  const input = root.querySelector<HTMLInputElement>('input[type="range"]')!;
  input.value = String(width);
  input.dispatchEvent(new Event('input', { bubbles: true }));
  flush();
}

const line = (root: HTMLElement) => root.querySelector<HTMLElement>('[data-toolbar-line]')!;
const fit = (root: HTMLElement) => root.querySelector('[data-readout="fit"]')!.textContent;

describe('ToolbarLine mock', () => {
  it('full, then view-menu below 800 of free width, then one-menu when compact; the chip never goes', () => {
    const root = mount(() => <ToolbarLineMock shell={shellOf()} />);
    expect(fit(root)).toBe('fit full');
    expect(line(root).querySelectorAll('[data-line-segment="view"] button')).toHaveLength(3);
    const fullFields = line(root).querySelectorAll('[data-field]').length;

    slide(root, 900);
    expect(fit(root)).toBe('fit view-menu');
    expect(button(line(root), 'View')).toBeTruthy();
    expect(line(root).querySelectorAll('[data-field]').length).toBeLessThan(fullFields);
    press(button(line(root), 'View'));
    expect(menuRow('Grid')).toBeTruthy();
    expect(line(root).querySelector('[data-line-chip]')).not.toBeNull();

    slide(root, 440);
    expect(fit(root)).toBe('fit one-menu');
    expect(line(root).querySelector('[data-line-segment="tools"]')).toBeNull();
    expect(line(root).querySelector('[data-line-chip]')).not.toBeNull();
    press(button(line(root), 'Tools and options'));
    expect(menuRow('Pen')).toBeTruthy();
    expect(menuRow('Text').getAttribute('aria-disabled')).toBe('true');
  });

  it('the options go under ⋯ first, by their declared widths', () => {
    const root = mount(() => <ToolbarLineMock shell={shellOf()} />);
    slide(root, 1060);
    const shown = line(root).querySelectorAll('[data-field]').length;
    expect(shown).toBeGreaterThan(0);
    expect(shown).toBeLessThan(5);
    press(button(line(root), `${5 - shown} more options`));
    expect(menuRow('Corner 6 px')).toBeTruthy();
  });

  it('follows the free rectangle as the left column folds', () => {
    const shell = shellOf();
    const root = mount(() => <ToolbarLineMock shell={shell} />);
    expect(line(root).style.left).toBe('228px');
    press(button(root, 'Fold left'));
    flush();
    expect(line(root).style.left).toBe('36px');
    expect(line(root).style.width).toBe(`${1120 - 28 - 16}px`);
  });
});
