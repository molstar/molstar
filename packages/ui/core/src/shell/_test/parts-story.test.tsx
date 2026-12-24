/** @jsxImportSource @molstar/ui/dom */
// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { flush, render } from '../../dom/index.js';
import { PartsDemo } from '../_stories/parts.stories.js';
import type { ShellPart } from '../shell-part.js';
import { windows } from '../parts/windows.js';

let cleanup = () => {};
afterEach(() => cleanup());

function mount(parts: readonly ShellPart[]) {
  const root = document.createElement('div');
  document.body.append(root);
  const dispose = render(() => <PartsDemo parts={parts} />, root);
  cleanup = () => (dispose(), root.remove());
  flush();
  return {
    press(name: string) {
      [...root.querySelectorAll('button')].find((b) => b.textContent!.trim() === name)!.click();
      flush();
    },
    /** The windows and strips drawn. */
    drawn: () => [root.querySelectorAll('[data-window]').length, root.querySelectorAll('[data-edge]').length],
    where: () => [...root.querySelectorAll('[data-where]')].map((e) => e.textContent!.trim()),
    said: () => root.querySelector('[data-said]')!.textContent!.trim(),
  };
}

describe('the Parts stories (shell §2.2)', () => {
  it('the core alone: a window is refused in words, a view of a window opens at the right', () => {
    const m = mount([]);
    expect(m.where()).toEqual(['Files: docked at the left', 'Notes: docked at the right, folded', 'Guide: closed']);
    m.press('Pop out Notes');
    expect(m.said()).toBe('This app has no windows');
    m.press('Show Guide');
    m.press('Fold the left');
    expect(m.said()).toBe('');
    expect(m.where()).toEqual([
      'Files: docked at the left, folded',
      'Notes: docked at the right',
      'Guide: docked at the right',
    ]);
    m.press('Undo');
    expect(m.where()[0]).toBe('Files: docked at the left');
    expect(m.drawn()).toEqual([0, 0]);
  });

  it('the core and windows: Notes pops out, Guide opens in a window', () => {
    const m = mount([windows()]);
    m.press('Pop out Notes');
    m.press('Show Guide');
    expect(m.said()).toBe('');
    expect(m.where().slice(1)).toEqual(['Notes: in a window', 'Guide: in a window']);
    expect(m.drawn()[0]).toBe(2);
    m.press('Undo');
    expect(m.where()[2]).toBe('Guide: closed');
  });
});
