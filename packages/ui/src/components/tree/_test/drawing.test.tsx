/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { derive } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, onTestFinished } from 'vitest';
import { DomHost, flush, render } from '../../../dom/index.js';
import { ListSelection } from '../../../selection/list-selection.js';
import { state } from '../../../state.js';
import { Tree } from '../tree.js';

// How a selection is drawn in a tree (tree §1, styles §8.5): members the selected fill and nothing else, neighbours one
// block, a lit row the lit step, the focus ring on one row, inside it; Tab rings the last member; a press keeps the
// cursor on the pressed row and hides the ring until a key.

const css = readFileSync(path.resolve(import.meta.dirname, '..', '_generated', 'tree.module.css.ts'), 'utf8');
/** The declarations of the first rule whose selector is `selector` (nested rules flattened by `&`). */
const block = (selector: string) => {
  const at = css.indexOf(`${selector} {`);
  return at < 0 ? '' : css.slice(at, css.indexOf('}', at));
};

describe('tree CSS', () => {
  it('a member takes the selected fill and nothing else; a lit row the lit step, the pointer’s hover the hover step', () => {
    expect(block('&[aria-selected="true"]')).toContain('background: var(--msui-control-active)');
    expect(block('&[data-lit], &[data-hover]')).toContain('background: var(--msui-control-lit)');
    expect(block('&:hover')).toContain('background: var(--msui-control-hover)');
    // No box, edge or border on a member, anywhere in the tree's rules.
    expect(css).not.toMatch(
      /aria-selected="true"\][^{]*\{[^}]*(outline|border(?!-(start|end)-(start|end)-radius)|box-shadow|accent)/,
    );
  });

  it('members next to each other are one block: the corners square where they meet, by `data-block`', () => {
    const first = block('.msui-tree-item[data-block="first"]');
    expect(first).toContain('border-end-start-radius: 0');
    expect(first).toContain('border-end-end-radius: 0');
    expect(block('.msui-tree-item[data-block="middle"]')).toContain('border-radius: 0');
    const last = block('.msui-tree-item[data-block="last"]');
    expect(last).toContain('border-start-start-radius: 0');
    expect(last).toContain('border-start-end-radius: 0');
  });

  it('the focus ring is inside the focused row; after a press it hides', () => {
    expect(block('&:focus-visible')).toContain('outline-offset: -2px');
    expect(block('.msui-tree-content[data-pressed] .msui-tree-item:focus-visible')).toContain('outline: none');
  });
});

interface Row {
  readonly id: string;
}

const ids = ['a', 'b', 'c', 'd', 'e'];

afterEach(() => {
  document.body.innerHTML = '';
});

function mount(members: string[] = [], lit: string[] = []) {
  const rows = state<readonly Row[]>(ids.map((id) => ({ id })));
  const selected = state<ReadonlySet<string>>(new Set(members));
  const litKeys = state<ReadonlySet<string>>(new Set(lit));
  const selection = new ListSelection<string>({
    port: { value: selected, set: (keys) => selected.set(new Set(keys)), clear: () => selected.set(new Set()) },
    rows: () => rows.value.map((r) => r.id),
  });
  const before = document.createElement('button');
  const container = document.createElement('div');
  document.body.append(before, container);
  const dispose = render(
    () => (
      <Tree
        rows={rows}
        rowKey={(r) => r.id}
        level={() => 0}
        selection={selection}
        render={(r) => ({ label: r.id, lit: derive(litKeys, (s) => s.has(r.id)) })}
        aria-label="Test tree"
      />
    ),
    container,
  );
  flush();
  const tree = container.querySelector<HTMLElement>('[role="tree"]')!;
  const item = (id: string) => container.querySelector<HTMLElement>(`[data-tree-key="${id}"] [role="treeitem"]`)!;
  const focused = () => document.activeElement?.closest<HTMLElement>('[data-tree-key]')?.dataset.treeKey;
  return { selected, litKeys, before, tree, item, focused, dispose };
}

describe('Tree drawing', () => {
  it('a lit row says so; a member of the selection does too, the fill being the selected one', () => {
    const t = mount(['b'], ['c']);
    expect(t.item('c').hasAttribute('data-lit')).toBe(true);
    expect(t.item('a').hasAttribute('data-lit')).toBe(false);
    t.litKeys.set(new Set());
    flush();
    expect(t.item('c').hasAttribute('data-lit')).toBe(false);
    t.dispose();
  });

  it('Tab into the tree rings the last member; with none, the first row', () => {
    const t = mount(['b', 'd']);
    t.before.focus();
    // No row active yet: the tree is the tab stop.
    expect(t.tree.tabIndex).toBe(0);
    t.tree.focus();
    expect(t.focused()).toBe('d');
    t.dispose();
    const u = mount();
    u.before.focus();
    u.tree.focus();
    expect(u.focused()).toBe('a');
    u.dispose();
  });

  it('Tab back onto the active row rings the last member when the selection moved meanwhile', () => {
    const t = mount();
    t.item('a').click();
    flush();
    t.before.focus();
    t.selected.set(new Set(['c', 'e']));
    flush();
    // Tab lands on the active row (its tabindex 0), from outside the tree.
    expect(t.item('a').tabIndex).toBe(0);
    t.item('a').focus();
    expect(t.focused()).toBe('e');
    t.dispose();
  });

  it('a press keeps the cursor on the pressed row, its ring hidden until a key; the arrows move from it', () => {
    const t = mount(['e']);
    t.before.focus();
    t.item('b').dispatchEvent(new MouseEvent('click', { bubbles: true, shiftKey: true }));
    flush();
    // Shift ranged to the last member (e) from no anchor (a click): the focus is the pressed row, not the last member.
    expect(t.focused()).toBe('b');
    expect(t.tree.hasAttribute('data-pressed')).toBe(true);
    // a key's move lands in the next frame (tree §1): run by hand
    const frames: ((time: number) => void)[] = [];
    const host = DomHost.requestAnimationFrame;
    DomHost.requestAnimationFrame = (f) => {
      frames.push(f);
    };
    onTestFinished(() => {
      DomHost.requestAnimationFrame = host;
    });
    t.item('b').dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowDown', bubbles: true }));
    flush();
    for (const f of frames.splice(0)) f(0);
    expect(t.focused()).toBe('c');
    expect(t.tree.hasAttribute('data-pressed')).toBe(false);
    t.dispose();
  });

  it('the anchor carries no mark of its own: a row pressed and toggled off draws as any other row', () => {
    const t = mount();
    t.item('b').click();
    t.item('b').dispatchEvent(new MouseEvent('click', { bubbles: true, ctrlKey: true }));
    flush();
    t.item('c').dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowDown', bubbles: true }));
    flush();
    expect(t.selected.value.size).toBe(0);
    const marks = (id: string) =>
      t
        .item(id)
        .getAttributeNames()
        .filter((n) => n !== 'tabindex')
        .sort();
    expect(marks('b')).toEqual(marks('a'));
    expect(t.item('b').hasAttribute('data-lit')).toBe(false);
    t.dispose();
  });

  it('a pointer press ahead of the focus is a press, not a Tab: no ring moves to the last member', () => {
    const t = mount(['e']);
    t.before.focus();
    t.tree.dispatchEvent(new Event('pointerdown', { bubbles: true }));
    t.item('b').focus();
    t.tree.dispatchEvent(new Event('pointerup', { bubbles: true }));
    expect(t.focused()).toBe('b');
    expect(t.tree.hasAttribute('data-pressed')).toBe(true);
    t.dispose();
  });
  it('a press released outside the tree ends there: a later Tab rings the last member, the ring shown', () => {
    const t = mount(['d']);
    t.before.focus();
    // pressed in the tree, released outside it, no focus moved
    t.tree.dispatchEvent(new Event('pointerdown', { bubbles: true }));
    document.body.dispatchEvent(new Event('pointerup', { bubbles: true }));
    t.tree.focus();
    expect(t.focused()).toBe('d');
    expect(t.tree.hasAttribute('data-pressed')).toBe(false);
    t.dispose();
  });
});
