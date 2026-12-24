/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { flush, flushFrame, render } from '@molstar/ui/dom';
import { styleText } from '@molstar/ui/styles/registry';
import { pointer } from '@molstar/ui/testing/gestures';
import { showPopovers } from '@molstar/ui/testing/popovers';
import { type LayerItem, LayerListModel } from '../layer-list-model.js';
import { LayerList } from '../layer-row.js';

let hidePopovers = () => {};
beforeAll(() => {
  hidePopovers = showPopovers();
});
afterAll(() => hidePopovers());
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
    edit: (ref) => {
      calls.push(['edit', ref]);
      return {
        phase: 'open',
        update: (v: unknown) => calls.push(['update', ref, v]),
        commit: () => calls.push(['commit', ref]),
        cancel: () => calls.push(['cancel', ref]),
      };
    },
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
    expect(calls).toEqual([
      ['edit', 's/l1'],
      ['update', 's/l1', 0xe5484d],
      ['commit', 's/l1'],
    ]);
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
      /\n(\.msui-view-row-row\[role="treeitem"\] \.msui-view-row-rowTrailing :is\(button[^{]*?) \{\n {2}opacity: 0;/
        .exec(styleText())![1]
        .replace('[role="treeitem"]', '');
    // the popover is not portaled: it is drawn in the row's trailing slot, where the rule reaches
    const trailing = rows()[0].querySelector('.msui-view-row-rowTrailing')!;
    expect(picker().closest('.msui-view-row-rowTrailing')).toBe(trailing);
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

  it('an amount’s slider: a drag is one edit, committed with its last value at the release', () => {
    const { calls, rows } = setup();
    const range = rows()[1].querySelector<HTMLInputElement>('input[type=range]')!;
    expect(range.value).toBe('40');
    expect(range.getAttribute('aria-valuetext')).toBe('40 %');
    range.dispatchEvent(pointer('pointerdown', { x: 0, y: 0 }));
    for (const v of ['70', '75']) {
      range.value = v;
      range.dispatchEvent(new Event('input', { bubbles: true }));
      flushFrame();
    }
    // released before the frame that would set the last input
    range.value = '80';
    range.dispatchEvent(new Event('input', { bubbles: true }));
    range.dispatchEvent(pointer('pointerup', { x: 0, y: 0 }));
    flushFrame();
    expect(calls).toEqual([
      ['edit', 's/l2'],
      ['update', 's/l2', 0.7],
      ['update', 's/l2', 0.75],
      ['update', 's/l2', 0.8],
      ['commit', 's/l2'],
    ]);
  });

  it.each(['Escape', 'pointercancel'])('%s in the middle of a drag cancels its edit', (how) => {
    const { calls, rows } = setup();
    const range = rows()[1].querySelector<HTMLInputElement>('input[type=range]')!;
    range.dispatchEvent(pointer('pointerdown', { x: 0, y: 0 }));
    range.value = '70';
    range.dispatchEvent(new Event('input', { bubbles: true }));
    flushFrame();
    range.dispatchEvent(
      how === 'Escape'
        ? new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true })
        : pointer(how, { x: 0, y: 0 }),
    );
    range.dispatchEvent(pointer('pointerup', { x: 0, y: 0 }));
    expect(calls.map((c) => c[0])).toEqual(['edit', 'update', 'cancel']);
    expect(range.value).toBe('40');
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
