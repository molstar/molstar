/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { State } from '@molstar/core/reactive';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { showPopovers } from '../../../testing/popovers.js';
import { type LayerItem, LayerListModel } from '../layer-list-model.js';
import { LayerList } from '../layer-row.js';

const viewCss = readFileSync(path.resolve(import.meta.dirname, '../../../shell/_generated/view.module.css.ts'), 'utf8');

let unshow: () => void;
beforeAll(() => {
  unshow = showPopovers();
});
afterAll(() => unshow());
afterEach(() => {
  document.body.innerHTML = '';
});

const initial: LayerItem[] = [
  { ref: 's/l1', kind: 'color', value: 0xedc948, where: 'S-102 A:7', group: 's' },
  { ref: 's/l2', kind: 'transparency', value: 0.4, where: 'S-102 A:9', group: 's' },
  {
    ref: 's/l3',
    kind: 'substance',
    value: { metalness: 0.1, roughness: 0.5, bumpiness: 0 },
    where: 'S-102',
    group: 's',
  },
];

function setup() {
  const items = new State<readonly LayerItem[]>(initial);
  const calls: unknown[][] = [];
  const model = new LayerListModel(items, {
    update: (...a) => calls.push(['update', ...a]),
    move: (...a) => calls.push(['move', ...a]),
    remove: (...a) => calls.push(['remove', ...a]),
    clear: () => calls.push(['clear']),
  });
  const box = document.createElement('div');
  document.body.append(box);
  render(() => <LayerList model={model} />, box);
  flush();
  const rows = () => [...box.querySelectorAll<HTMLElement>('[data-layers] > [data-id]')];
  return { box, items, calls, rows, model };
}

describe('LayerList', () => {
  it('a row per layer: the target as the label, the value in words, a drawn swatch for a color', () => {
    const { rows } = setup();
    expect(rows().map((r) => r.dataset.id)).toEqual(['s/l1', 's/l2', 's/l3']);
    const first = rows()[0];
    expect(first.textContent).toContain('S-102 A:7');
    expect(first.textContent).toContain('#edc948');
    const tile = first.querySelector<HTMLButtonElement>('button[aria-haspopup=dialog]')!;
    expect(tile.getAttribute('style')).toMatch(/#edc948/);
    expect(rows()[1].textContent).toContain('transparency 40 %');
  });

  it('remove is always a button of the row (not hover-only); Clear all with more than one', () => {
    const { box, calls, rows } = setup();
    const remove = rows()[1].querySelector<HTMLButtonElement>('button[aria-label=Remove]')!;
    expect(remove.hasAttribute('data-row-state')).toBe(false);
    remove.click();
    const clear = [...box.querySelectorAll('button')].find((b) => b.textContent === 'Clear all')!;
    clear.click();
    expect(calls).toEqual([['remove', 's/l2'], ['clear']]);
  });

  it('a pick in the swatch’s picker updates the layer; the row follows the new value in place', () => {
    const { items, calls, rows } = setup();
    const before = rows()[0];
    before.querySelector<HTMLButtonElement>('button[aria-haspopup=dialog]')!.click();
    flush();
    const picker = document.querySelector<HTMLElement>('[role=dialog]')!;
    picker.querySelector<HTMLButtonElement>('[aria-label="229, 72, 77"]')!.click();
    flush();
    expect(calls.at(-1)).toEqual(['update', 's/l1', 0xe5484d, undefined]);
    items.set(items.value.map((i) => (i.ref === 's/l1' ? { ...i, value: 0xe5484d } : i)));
    flush();
    expect(rows()[0]).toBe(before);
    expect(rows()[0].textContent).toContain('#e5484d');
  });

  it('after a pick the picker’s swatch rows are drawn: the tree rows’ hover-only actions rule never reaches its popover', () => {
    const { items, rows } = setup();
    rows()[0].querySelector<HTMLButtonElement>('button[aria-haspopup=dialog]')!.click();
    flush();
    const picker = () => document.querySelector<HTMLElement>('[role=dialog]')!;
    picker().querySelector<HTMLButtonElement>('[aria-label="229, 72, 77"]')!.click();
    items.set(items.value.map((i) => (i.ref === 's/l1' ? { ...i, value: 0xe5484d } : i)));
    flush();
    const swatches = [...picker().querySelectorAll<HTMLElement>('[role=radiogroup] [role=radio]')];
    expect(swatches.length).toBe(16);
    for (const s of swatches) expect(s.style.background).not.toBe('');
    // the rule that hides a tree row's actions until hover (styles §8.5), read from the generated CSS (jsdom draws
    // nothing), applied to this list as if its rows were a tree's (`treeitem`): the row's own Remove matches it, no
    // swatch of the popover in the row's slot does
    const hidden =
      /\n(\.msui-shell-view-row\[role="treeitem"\] \.msui-shell-view-rowTrailing :is\(button[^{]*?) \{\n {2}opacity: 0;/
        .exec(viewCss)![1]
        .replace('[role="treeitem"]', '');
    // the popover is not portaled: it is drawn in the row's trailing slot, where the rule reaches
    const trailing = rows()[0].querySelector('.msui-shell-view-rowTrailing')!;
    expect(picker().closest('.msui-shell-view-rowTrailing')).toBe(trailing);
    // the rule applied as the page applies it (its selector as generated, the row neither hovered nor focused: jsdom
    // cannot parse the nested reveal), then the computed opacity read: the row's Remove hidden, every swatch drawn
    const style = document.createElement('style');
    style.textContent = `${hidden} { opacity: 0; }`;
    document.head.append(style);
    try {
      expect(getComputedStyle(rows()[0].querySelector('button[aria-label=Remove]')!).opacity).toBe('0');
      expect(swatches.map((s) => getComputedStyle(s).opacity).filter((o) => o === '0')).toEqual([]);
    } finally {
      style.remove();
    }
  });

  it('an amount’s slider updates the layer with the amount; a press to a release is one gesture', async () => {
    const { calls, rows } = setup();
    const range = rows()[1].querySelector<HTMLInputElement>('input[type=range]')!;
    expect(range.value).toBe('40');
    range.dispatchEvent(new Event('pointerdown', { bubbles: true }));
    range.value = '70';
    range.dispatchEvent(new Event('input', { bubbles: true }));
    await new Promise((r) => requestAnimationFrame(() => r(undefined)));
    flush();
    window.dispatchEvent(new Event('pointerup'));
    expect(calls.at(-1)?.slice(0, 3)).toEqual(['update', 's/l2', 0.7]);
    expect(calls.at(-1)?.[3]).toMatch(/^layer-list:/);
  });

  it('a release before the frame that publishes the last input keeps that input in the gesture', async () => {
    const { calls, rows } = setup();
    const range = rows()[1].querySelector<HTMLInputElement>('input[type=range]')!;
    range.dispatchEvent(new Event('pointerdown', { bubbles: true }));
    range.value = '55';
    range.dispatchEvent(new Event('input', { bubbles: true }));
    // released before the frame runs: the gesture has ended when the value is published
    window.dispatchEvent(new Event('pointerup'));
    await new Promise((r) => requestAnimationFrame(() => r(undefined)));
    flush();
    expect(calls.at(-1)?.slice(0, 3)).toEqual(['update', 's/l2', 0.55]);
    expect(calls.at(-1)?.[3]).toMatch(/^layer-list:/);
  });

  it('the grip’s arrows move the layer one place; the first and last cannot leave the list', () => {
    const { calls, rows } = setup();
    const grip = (i: number) => rows()[i].querySelector<HTMLElement>('[data-grip]')!;
    grip(1).dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowUp', bubbles: true, cancelable: true }));
    grip(0).dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowUp', bubbles: true, cancelable: true }));
    expect(calls).toEqual([['move', 's/l2', 0]]);
  });

  it('a material has an edit button: its popover holds a slider per part', () => {
    const { calls, rows } = setup();
    rows()[2].querySelector<HTMLButtonElement>('button[aria-label="Edit material"]')!.click();
    flush();
    const sliders = [...document.querySelectorAll<HTMLInputElement>('[popover] input[type=range]')];
    expect(sliders.map((s) => s.getAttribute('aria-label'))).toEqual(['Metalness', 'Roughness', 'Bumpiness']);
    expect(sliders[1].value).toBe('50');
    expect(calls).toEqual([]);
  });
});
