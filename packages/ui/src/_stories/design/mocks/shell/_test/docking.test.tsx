/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush } from '../../../../../dom/index.js';
import { DockingMock, standInShell } from '../docking.js';
import { button, key, mount, press, unmountAll } from './support.js';

// The Docking mock's twin: the canvas keeps its size across a fold in `over`; the press focuses it.

beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false, addEventListener() {}, removeEventListener() {} }));
});
afterEach(unmountAll);

const canvasBox = (root: HTMLElement) => root.querySelector<HTMLElement>('[data-canvas-box]')!;
const size = (el: HTMLElement) => `${el.style.width}×${el.style.height}`;

describe('Docking mock', () => {
  it('in over, the canvas keeps its size across a fold; the free rectangle and marker follow', () => {
    const shell = standInShell();
    const root = mount(() => <DockingMock shell={shell} />);
    press(button(root, 'over'));
    flush();
    expect(shell.layout.value.docking).toBe('over');
    const before = size(canvasBox(root));
    expect(before).toBe('760px×420px');
    const marker = root.querySelector<HTMLElement>('[data-marker]')!;
    const at = marker.style.transform;
    const writes = shell.freeWrites;
    press(button(root, 'Fold left'));
    flush();
    expect(size(canvasBox(root))).toBe(before);
    expect(shell.free.value.x).toBe(28);
    expect(shell.freeWrites).toBe(writes + 1);
    expect(marker.style.transform).not.toBe(at);
    press(button(root, 'Fold left'));
    flush();
    expect(size(canvasBox(root))).toBe(before);
    expect(shell.free.value.x).toBe(200);
  });

  it('in beside, the canvas is the free rectangle and changes with a fold', () => {
    const shell = standInShell();
    const root = mount(() => <DockingMock shell={shell} />);
    const before = size(canvasBox(root));
    press(button(root, 'Fold bottom'));
    flush();
    expect(size(canvasBox(root))).not.toBe(before);
    // The bottom group folds to one button: the main area at full height.
    expect(canvasBox(root).style.height).toBe('420px');
  });

  it('right fold adds no strip', () => {
    const shell = standInShell();
    const root = mount(() => <DockingMock shell={shell} />);
    const before = Number.parseFloat(canvasBox(root).style.width);
    const header = root.querySelector<HTMLElement>('[data-group-header="right"]')!;
    press(button(header, 'Fold Properties'));
    flush();
    expect(shell.group('right').fold).toBe('person');
    // One vertical button column at the right: the rail, its buttons the column's views; no edge strip anywhere.
    expect(root.querySelectorAll('[aria-orientation="vertical"]')).toHaveLength(1);
    expect(root.querySelector('[data-edge]')).toBeNull();
    expect(root.querySelector<HTMLElement>('[data-home="right"]')!.style.display).toBe('none');
    const rail = root.querySelector<HTMLElement>('[data-rail]')!;
    expect(button(rail, 'Properties')).toBeTruthy();
    expect(button(rail, 'Outline')).toBeTruthy();
    // The main area grew by the column's width.
    expect(Number.parseFloat(canvasBox(root).style.width)).toBe(before + 220);
    expect(shell.free.value.width).toBe(760 - 200 - 36);
    press(button(rail, 'Outline'));
    flush();
    expect(shell.group('right').fold).toBeUndefined();
    expect(Number.parseFloat(canvasBox(root).style.width)).toBe(before);
  });

  it('a press on the canvas focuses it in over: a ring and the line', () => {
    const shell = standInShell({ docking: 'over' });
    const root = mount(() => <DockingMock shell={shell} />);
    const canvas = root.querySelector<HTMLElement>('[data-canvas]')!;
    press(canvas);
    expect(document.activeElement).toBe(canvas);
    expect(root.querySelector<HTMLElement>('[data-focus-ring]')!.style.display).toBe('block');
    key(canvas, 'Escape');
    expect(root.querySelector('[data-keys-line]')!.textContent).toContain('keys reach the canvas · last: Escape');
  });

  it('in beside, a press does not focus the canvas unless focusOnPress', () => {
    const shell = standInShell();
    const root = mount(() => <DockingMock shell={shell} />);
    const canvas = root.querySelector<HTMLElement>('[data-canvas]')!;
    press(canvas);
    expect(document.activeElement).not.toBe(canvas);
    press(button(root, 'focusOnPress'));
    press(canvas);
    expect(document.activeElement).toBe(canvas);
  });
});
