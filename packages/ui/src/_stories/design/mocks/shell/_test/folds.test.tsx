/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush } from '../../../../../dom/index.js';
import { standInShell } from '../docking.js';
import { FoldsMock } from '../folds.js';
import { button, menuRow, mount, press, unmountAll } from './support.js';

// The Folds mock's twin: rest and wake, a hand fold kept at wake, reveal, the edge, Remove and Put back.

beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false, addEventListener() {}, removeEventListener() {} }));
});
afterEach(unmountAll);

const group = (root: HTMLElement, id: string) => root.querySelector<HTMLElement>(`[data-group="${id}"]`);

describe('Folds mock', () => {
  it('rests and wakes a part; a hand fold stays folded at wake; reveal unfolds it', () => {
    const shell = standInShell();
    const root = mount(() => <FoldsMock shell={shell} />);
    press(button(root, 'Content gone'));
    flush();
    expect(shell.group('right-lower').fold).toBe('part');
    expect(group(root, 'right-lower')!.querySelector('[data-folded]')).not.toBeNull();
    press(button(root, 'Content back'));
    flush();
    expect(shell.group('right-lower').fold).toBeUndefined();
    expect(group(root, 'right-lower')!.querySelector('[data-folded]')).toBeNull();

    // By hand: its header's fold button.
    press(button(group(root, 'right-lower')!, 'Fold Outline'));
    flush();
    expect(shell.group('right-lower').fold).toBe('person');
    press(button(root, 'Content gone'));
    press(button(root, 'Content back'));
    flush();
    expect(shell.group('right-lower').fold).toBe('person');
    expect(group(root, 'right-lower')!.querySelector('[data-folded]')).not.toBeNull();

    press(button(root, 'Reveal Outline'));
    flush();
    expect(shell.group('right-lower').fold).toBeUndefined();
  });

  it('a column folds to its 28 px edge with icons and badges; an edge icon unfolds it on that view', () => {
    const shell = standInShell();
    const root = mount(() => <FoldsMock shell={shell} />);
    press(button(group(root, 'left')!, 'Fold Files'));
    flush();
    const edge = root.querySelector<HTMLElement>('[data-edge="left"]')!;
    expect(edge).not.toBeNull();
    expect(root.querySelector<HTMLElement>('[data-home="left"]')!.style.width).toBe('28px');
    expect(edge.querySelector('[data-badge="3"]')).not.toBeNull();
    press(button(edge, 'Files'));
    flush();
    expect(shell.group('left').fold).toBeUndefined();
    expect(root.querySelector('[data-edge="left"]')).toBeNull();
  });

  it("the bottom group folds to one button in the rail's foot: no band, its badges summed, unfold on the last view", () => {
    const shell = standInShell();
    const root = mount(() => <FoldsMock shell={shell} />);
    shell.register(
      { id: 'output', title: 'Output', icon: 'terminal', badge: new State<number | undefined>(4) },
      'bottom',
    );
    flush();
    press(button(group(root, 'bottom')!, 'Output'));
    press(button(group(root, 'bottom')!, 'Fold Output'));
    flush();
    const bottom = root.querySelector<HTMLElement>('[data-home="bottom"]')!;
    expect(bottom.style.display).toBe('none');
    expect(bottom.querySelector('[data-group]')).toBeNull();
    expect(root.querySelector<HTMLElement>('[data-canvas-box]')!.style.height).toBe('420px');
    expect(root.querySelector('[data-bottom-handle]')).toBeNull();
    const foot = root.querySelector<HTMLElement>('[data-rail] [data-rail-foot]')!;
    expect(foot).not.toBeNull();
    expect(foot.querySelector('[data-badge="5"]')).not.toBeNull();
    const fold = button(foot, 'Notes · Output');
    expect(fold.getAttribute('aria-label')).toBe('Notes · Output, 5');
    press(fold);
    flush();
    expect(shell.group('bottom').fold).toBeUndefined();
    expect(shell.group('bottom').active).toBe('output');
    expect(bottom.style.height).toBe('120px');
    expect(root.querySelector('[data-rail-foot]')).toBeNull();
  });

  it("with bottomFold handle: one tab at the main area's bottom edge at the group's start; reveal unfolds it", () => {
    const shell = standInShell();
    const root = mount(() => <FoldsMock shell={shell} />);
    press(button(root, 'handle'));
    press(button(group(root, 'bottom')!, 'Fold Notes'));
    flush();
    expect(root.querySelector<HTMLElement>('[data-home="bottom"]')!.style.display).toBe('none');
    expect(root.querySelector('[data-rail-foot]')).toBeNull();
    const handle = root.querySelector<HTMLElement>('[data-bottom-handle]')!;
    expect(handle.style.left).toBe('208px');
    expect(handle.style.bottom).toBe('0px');
    expect(handle.querySelector('[data-badge="1"]')).not.toBeNull();
    press(button(handle, 'Notes'));
    flush();
    expect(shell.group('bottom').fold).toBeUndefined();
    expect(root.querySelector('[data-bottom-handle]')).toBeNull();
    press(button(group(root, 'bottom')!, 'Fold Notes'));
    press(button(root, 'Reveal Notes'));
    flush();
    expect(root.querySelector<HTMLElement>('[data-home="bottom"]')!.style.height).toBe('120px');
  });

  it('unchanged: a lower group folds to its 32 px header inside its open column; the left keeps its 28 px edge', () => {
    const shell = standInShell();
    const root = mount(() => <FoldsMock shell={shell} />);
    press(button(group(root, 'right-lower')!, 'Fold Outline'));
    press(button(group(root, 'left')!, 'Fold Files'));
    flush();
    const right = root.querySelector<HTMLElement>('[data-home="right"]')!;
    expect(right.style.width).toBe('220px');
    const lower = right.querySelector<HTMLElement>('[data-group="right-lower"]')!;
    expect(lower.style.flex).toBe('0 0 32px');
    expect(lower.querySelector('[data-folded]')).not.toBeNull();
    expect(button(lower, 'Outline')).toBeTruthy();
    expect(right.querySelector('[data-group="right"] [data-folded]')).toBeNull();
    expect(root.querySelector<HTMLElement>('[data-home="left"]')!.style.width).toBe('28px');
    expect(shell.free.value).toEqual({ x: 28, y: 0, width: 760 - 28 - 220 - 36, height: 420 - 120 });
  });

  it("the header's order: title, the view's actions, ⋯, the fold button last; the menu's rows", () => {
    const shell = standInShell();
    const root = mount(() => <FoldsMock shell={shell} />);
    const header = root.querySelector<HTMLElement>('[data-group-header="left"]')!;
    const names = [...header.querySelectorAll('button')].map(
      (b) => b.getAttribute('aria-label') ?? b.textContent?.trim(),
    );
    expect(names).toEqual(['Files', 'New file', 'Files menu', 'Fold Files']);
    expect(header.lastElementChild!.getAttribute('aria-label')).toBe('Fold Files');

    press(button(header, 'Files menu'));
    const rows = [...document.querySelectorAll('[role^="menuitem"]')].map((r) => r.textContent?.trim());
    expect(rows).toEqual(['Fold', 'Move…', 'Float', 'Remove from layout', 'Reset layout']);
    press(menuRow('Fold'));
    flush();
    expect(shell.group('left').fold).toBe('person');

    press(button(root.querySelector<HTMLElement>('[data-group-header="bottom"]')!, 'Notes menu'));
    press(menuRow('Reset layout'));
    flush();
    expect(shell.group('left').fold).toBeUndefined();
  });

  it('Remove from layout in the view menu; Put back from the rail menu', () => {
    const shell = standInShell();
    const root = mount(() => <FoldsMock shell={shell} />);
    press(button(group(root, 'bottom')!, 'Notes menu'));
    press(menuRow('Remove from layout'));
    flush();
    expect(shell.layout.value.hidden).toEqual(['notes']);
    expect(root.querySelector<HTMLElement>('[data-home="bottom"]')!.style.display).toBe('none');
    press(button(root, 'Rail menu'));
    press(menuRow('Put back Notes'));
    flush();
    expect(shell.layout.value.hidden).toEqual([]);
    expect(root.querySelector<HTMLElement>('[data-home="bottom"]')!.style.display).toBe('block');
  });
});
