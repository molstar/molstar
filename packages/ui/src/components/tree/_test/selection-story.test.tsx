/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { KeyPlatform } from '../../../commands/keys.js';
import { flush, render } from '../../../dom/index.js';
import { BenchModel, SelectionBench } from '../_stories/selection-bench.js';

// The selection story's bench (Components/Tree/Selection): a tree, a list and a stand-in canvas share one selection
// and one hovered row; the keys are the built grammar's.

let mac: boolean;
beforeEach(() => {
  mac = KeyPlatform.mac;
  KeyPlatform.mac = false;
});
afterEach(() => {
  KeyPlatform.mac = mac;
  document.body.innerHTML = '';
});

function mount() {
  const model = new BenchModel();
  const container = document.createElement('div');
  document.body.append(container);
  const dispose = render(() => <SelectionBench model={model} />, container);
  flush();
  const treeRow = (id: string) =>
    container.querySelector<HTMLElement>(`[data-bench-tree] [data-tree-key="${id}"] [role="treeitem"]`)!;
  const listRow = (name: string) =>
    [...container.querySelectorAll<HTMLElement>('[data-bench-list] [role="option"]')].find(
      (o) => o.textContent === name,
    )!;
  const shape = (id: string) => container.querySelector<HTMLElement>(`[data-shape="${id}"]`)!;
  return { model, treeRow, listRow, shape, dispose };
}

describe('the selection story', () => {
  it('a range in the tree is the list’s members too; Mod+A in the list, Escape in the tree', () => {
    const t = mount();
    t.treeRow('docs/notes.txt').click();
    t.treeRow('docs/todo.txt').dispatchEvent(new MouseEvent('click', { bubbles: true, shiftKey: true }));
    flush();
    expect([...t.model.selected.value]).toEqual(['docs/notes.txt', 'docs/plan.txt', 'docs/todo.txt']);
    expect(t.listRow('plan.txt').getAttribute('aria-selected')).toBe('true');
    expect(t.shape('docs/plan.txt').getAttribute('aria-pressed')).toBe('true');
    t.listRow('main.ts').dispatchEvent(new KeyboardEvent('keydown', { key: 'a', ctrlKey: true, bubbles: true }));
    flush();
    expect(t.model.selected.value.size).toBe(9);
    t.treeRow('f:docs').dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    flush();
    expect(t.model.selected.value.size).toBe(0);
    t.dispose();
  });

  it('a hover on a shape lights its rows; a selected folder lights its files', () => {
    const t = mount();
    t.shape('source/util.ts').dispatchEvent(new Event('pointerover', { bubbles: true }));
    flush();
    expect(t.treeRow('source/util.ts').hasAttribute('data-hover')).toBe(true);
    expect(t.listRow('util.ts').hasAttribute('data-lit')).toBe(true);
    t.treeRow('f:pictures').click();
    flush();
    expect(t.treeRow('pictures/logo.png').hasAttribute('data-lit')).toBe(true);
    expect(t.treeRow('docs/plan.txt').hasAttribute('data-lit')).toBe(false);
    t.dispose();
  });
});
