/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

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

  it('the bottom group folds to its header; reveal unfolds it', () => {
    const shell = standInShell();
    const root = mount(() => <FoldsMock shell={shell} />);
    press(button(group(root, 'bottom')!, 'Fold Notes'));
    flush();
    expect(root.querySelector<HTMLElement>('[data-home="bottom"]')!.style.height).toBe('32px');
    press(button(root, 'Reveal Notes'));
    flush();
    expect(root.querySelector<HTMLElement>('[data-home="bottom"]')!.style.height).toBe('120px');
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
