/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `ViewRow`'s sizes (styles §8.5): compact (md, one line) and expanded (lg, a picture and two lines). jsdom lays nothing
// out, so the layout is read from the generated CSS's text, as `row-css.test.ts` does.

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { derive, State } from '@molstar/core/reactive';
import { afterAll, describe, expect, it } from 'vitest';
import { Button } from '../../button/button.js';
import { Icon } from '../../icon/icon.js';
import type { TreeRowView } from '../../tree/tree.js';
import { flush, render } from '../../../dom/index.js';
import { applyGeneratedSheet } from '../../../testing/sheet.js';
import { ViewRow } from '../row.js';

const viewModule = path.resolve(import.meta.dirname, '..', '_generated', 'row.module.css.ts');
const css = readFileSync(path.resolve(import.meta.dirname, '..', '_generated', 'row.module.css.ts'), 'utf8');
const block = (selector: string) => {
  const at = css.indexOf(`${selector} {`);
  return at < 0 ? '' : css.slice(at, css.indexOf('\n}', at));
};

function mount(content: () => any) {
  const container = document.createElement('div');
  document.body.append(container);
  const dispose = render(content, container);
  return {
    row: container.querySelector<HTMLElement>('.msui-row')!,
    dispose: () => {
      dispose();
      container.remove();
    },
  };
}

const picture = () => <img alt="" src="data:image/gif;base64,R0lGODlhAQABAAAAACw=" />;
const more = () => <Button variant="ghost" size="xs" icon={<Icon name="ellipsis" />} title="More" />;

describe("a row's icon", () => {
  it('named by a state it is drawn as an icon, and again as the state moves: never its name as text', () => {
    const failed = new State(false);
    const m = mount(() => <ViewRow label="A" icon={derive(failed, (f) => (f ? 'circle-alert' : 'volume-2'))} />);
    const slot = m.row.querySelector('.msui-slot')!;
    expect(slot.textContent).toBe('');
    const first = slot.querySelector('svg')!;
    expect(first).not.toBeNull();
    failed.set(true);
    flush();
    expect(slot.textContent).toBe('');
    expect(slot.querySelectorAll('svg')).toHaveLength(1);
    expect(slot.querySelector('svg')).not.toBe(first);
    m.dispose();
  });
});

describe('a row on its way out (commands §4.8)', () => {
  it('is marked, and neither it nor its controls take a press, until it is back; the focus stays', () => {
    const removed = new State(false);
    let row = 0;
    let control = 0;
    const m = mount(() => (
      <ViewRow
        label="A"
        removed={removed}
        onClick={() => row++}
        trailing={<Button icon="x" title="Remove" onClick={() => control++} />}
      />
    ));
    const button = m.row.querySelector('button')!;
    button.focus();
    removed.set(true);
    flush();
    expect([m.row.hasAttribute('data-removed'), m.row.getAttribute('aria-disabled')]).toEqual([true, 'true']);
    button.click();
    m.row.click();
    expect([row, control, document.activeElement === button]).toEqual([0, 0, true]);
    removed.set(false);
    flush();
    expect([m.row.hasAttribute('data-removed'), m.row.hasAttribute('aria-disabled')]).toEqual([false, false]);
    button.click();
    expect(control).toBe(1);
    m.dispose();
  });
});

describe('ViewRow sizes (styles §8.5)', () => {
  const remove = applyGeneratedSheet(viewModule);
  afterAll(remove);

  it('compact is the default: one line, no size mark, the icon slot', () => {
    const { row, dispose } = mount(() => <ViewRow icon="camera" label="1. Overview" description="#overview · All" />);
    expect(row.hasAttribute('data-size')).toBe(false);
    expect(row.querySelector('.msui-slot')).not.toBeNull();
    dispose();
  });

  it("an icon by name is one of the names, a row's as a button's and a tree's (styles §4.1)", () => {
    const { row, dispose } = mount(() => <ViewRow icon="circle" label="A" />);
    expect(row.querySelector('.msui-slot svg')).not.toBeNull();
    // @ts-expect-error a name of no icon
    void (() => <ViewRow icon="circle-dot" label="A" />);
    // @ts-expect-error a name of no icon
    void (() => <Button icon="circle-dot" title="A" />);
    // @ts-expect-error a name of no icon
    const view: TreeRowView = { icon: 'circle-dot', label: 'A' };
    expect(view.label).toBe('A');
    dispose();
  });

  it('lg renders two lines: the label over the muted description, each its own tooltip part', () => {
    const { row, dispose } = mount(() => (
      <ViewRow size="lg" icon={picture()} label="2. The contact site" description="#contact site · The pocket" />
    ));
    expect(row.getAttribute('data-size')).toBe('lg');
    const parts = [...row.querySelectorAll('[data-tip-part]')].map((p) => p.textContent);
    expect(parts).toEqual(['2. The contact site', '#contact site · The pocket']);
    // The text column stacks its parts (two lines), each one line of its own: neither trails the other.
    expect(row.querySelector('[data-trails]')).toBeNull();
    const lg = block('.msui-view-row-row[data-size="lg"]');
    expect(lg).toContain('height: calc(2 * var(--msui-row))');
    expect(lg).toMatch(/\.msui-view-row-rowText \{[^}]*flex-flow: column/);
    dispose();
  });

  it('lg keeps the media slot when it is empty, wider than the icon slot (64 × 44), so names start on one column', () => {
    const { row, dispose } = mount(() => <ViewRow size="lg" label="3. No picture" description="#bare" />);
    const slot = row.querySelector('.msui-slot');
    expect(slot).not.toBeNull();
    expect(slot!.childNodes.length).toBe(0);
    const lg = block('.msui-view-row-row[data-size="lg"]');
    expect(lg).toContain('--msui-row-media-width: calc(16 * var(--msui-unit))');
    expect(lg).toContain('--msui-row-media-height: calc(11 * var(--msui-unit))');
    expect(lg).toContain('grid-template-columns: var(--msui-row-media-width) minmax(0, 1fr) auto');
    expect(lg).toMatch(/> \.msui-slot \{[^}]*width: var\(--msui-row-media-width\)/);
    dispose();
  });

  it('lg actions follow the row rule: the trailing column is the same, and nothing in lg changes when they show', () => {
    const { row, dispose } = mount(() => <ViewRow size="lg" label="4. A step" trailing={more()} />);
    const trailing = row.querySelector('.msui-view-row-rowTrailing');
    expect(trailing?.querySelector('button')).not.toBeNull();
    expect(css).toMatch(
      /\.msui-view-row-row\[role="treeitem"\] \.msui-view-row-rowTrailing :is\(button, \[role="button"\]\):not\(\[data-row-state\][^{]*\) \{\s*opacity: 0/,
    );
    expect(block('.msui-view-row-row[data-size="lg"]')).not.toContain('opacity');
    dispose();
  });

  it('a state switches the size in place: the same row, its focus kept (a list’s view switch)', () => {
    const size = new State<'md' | 'lg'>('md');
    const { row, dispose } = mount(() => <ViewRow size={size} tabIndex={0} label="5. Switch" />);
    row.focus();
    expect(row.getAttribute('data-size')).not.toBe('lg');
    size.set('lg');
    flush();
    expect(row.getAttribute('data-size')).toBe('lg');
    expect(row.isConnected && document.activeElement === row).toBe(true);
    dispose();
  });

  it('lg and plain: no slot, the text on the column', () => {
    const { row, dispose } = mount(() => <ViewRow size="lg" plain label="Facts" description="Two lines" />);
    expect(row.querySelector('.msui-slot')).toBeNull();
    // the text on the column: one wide column then the trailing's, not the picture's slot first
    const columns = (el: HTMLElement) => getComputedStyle(el).getPropertyValue('grid-template-columns');
    const plain = columns(row);
    expect(plain).toMatch(/^minmax\(0, 1fr\) auto/);
    const withSlot = mount(() => <ViewRow size="lg" icon={picture()} label="Facts" description="Two lines" />);
    expect(columns(withSlot.row)).not.toBe(plain);
    withSlot.dispose();
    dispose();
  });

  it("a tree row's actions: hover reveal for a fine pointer only; always on a coarse pointer, and on the picked row", () => {
    // jsdom has no hover: the picked row (`aria-selected`) is one of the states that reveal the actions
    const { row, dispose } = mount(() => (
      <ViewRow label="Facts" trailing={<Button variant="ghost" size="xs" title="More" />} />
    ));
    row.setAttribute('role', 'treeitem');
    const action = row.querySelector<HTMLElement>('button')!;
    expect(getComputedStyle(action).opacity).toBe('0');
    row.setAttribute('aria-selected', 'true');
    expect(getComputedStyle(action).opacity).toBe('1');
    row.setAttribute('aria-selected', 'false');
    action.setAttribute('aria-expanded', 'true');
    expect(getComputedStyle(action).opacity).toBe('1');
    // always on a coarse pointer: jsdom cannot match the media, so the rule's text holds it
    const at = css.indexOf('.msui-view-row-row[role="treeitem"] .msui-view-row-rowTrailing :is(button');
    const rule = css.slice(at, css.indexOf('\n}\n', at));
    expect(rule).toMatch(/@media \(hover: none\), \(pointer: coarse\) \{\s*opacity: 1/);
    dispose();
  });
});
