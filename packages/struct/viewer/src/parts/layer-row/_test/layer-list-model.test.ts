/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { describe, expect, it } from 'vitest';
import { type LayerItem, LayerListModel, layerEditor, layerWords } from '../layer-list-model.js';

const items: LayerItem[] = [
  { ref: 'a/l1', kind: 'color', value: 0xedc948, where: 'S-102 A:7', group: 'a' },
  { ref: 'b/l1', kind: 'transparency', value: 0.4, where: '2XYZ', group: 'b' },
  { ref: 'a/l2', kind: 'emissive', value: 0.25, where: 'S-102 A:9', group: 'a' },
  {
    ref: 'a/l3',
    kind: 'substance',
    value: { metalness: 0.1, roughness: 0.5, bumpiness: 0 },
    where: 'S-102',
    group: 'a',
  },
];

function setup(list: readonly LayerItem[] = items) {
  const calls: unknown[][] = [];
  const model = new LayerListModel(new State(list), {
    update: (...a) => calls.push(['update', ...a]),
    move: (...a) => calls.push(['move', ...a]),
    remove: (...a) => calls.push(['remove', ...a]),
    clear: () => calls.push(['clear']),
  });
  return { model, calls };
}

describe('layer words and editors', () => {
  it('a value in words, a color as its hex, glow for emissive', () => {
    expect(layerWords('color', 0xedc948)).toBe('#edc948');
    expect(layerWords('transparency', 0.4)).toBe('transparency 40 %');
    expect(layerWords('emissive', 0.25)).toBe('glow 25 %');
    expect(layerWords('substance', { metalness: 0 })).toBe('material');
    expect(layerWords('color', 'clear')).toBe('color reset');
  });

  it('the editor by kind; none for a reset and for a kind it does not know', () => {
    expect(layerEditor('color', 1)).toBe('color');
    expect(layerEditor('emissive', 0.2)).toBe('amount');
    expect(layerEditor('substance', { metalness: 0, roughness: 1, bumpiness: 0 })).toBe('material');
    expect(layerEditor('color', 'clear')).toBeUndefined();
    expect(layerEditor('clipping', 3)).toBeUndefined();
  });
});

describe('LayerListModel', () => {
  it('a pick or an amount is an update of the layer; amounts are held to 0..1', () => {
    const { model, calls } = setup();
    model.setColor('a/l1', 0xff0000);
    model.setAmount('b/l1', 1.5);
    expect(calls).toEqual([
      ['update', 'a/l1', 0xff0000, undefined],
      ['update', 'b/l1', 1, undefined],
    ]);
  });

  it('a gesture: the updates between begin and end share one text, a later one another, none outside', () => {
    const { model, calls } = setup();
    model.beginGesture();
    model.setAmount('b/l1', 0.1);
    model.setAmount('b/l1', 0.2);
    model.endGesture();
    model.setAmount('b/l1', 0.3);
    model.beginGesture();
    model.setAmount('b/l1', 0.4);
    const g = calls.map((c) => c[3]);
    expect(typeof g[0]).toBe('string');
    expect(g[1]).toBe(g[0]);
    expect(g[2]).toBeUndefined();
    expect(g[3]).not.toBe(g[0]);
  });

  it('a material part keeps the others', () => {
    const { model, calls } = setup();
    model.setMaterial('a/l3', 'roughness', 0.9);
    expect(calls).toEqual([['update', 'a/l3', { metalness: 0.1, roughness: 0.9, bumpiness: 0 }, undefined]]);
  });

  it('a drop is the place among its group’s layers; a drop in its own place runs nothing', () => {
    const { model, calls } = setup();
    // a/l1 dropped before the last row (a/l3) of the list without it: the 2nd place of group a (l2, l3 remain)
    model.move('a/l1', 2);
    // dropped first: its own place
    model.move('a/l1', 0);
    // dropped after the last
    model.move('a/l1', 3);
    expect(calls).toEqual([
      ['move', 'a/l1', 1],
      ['move', 'a/l1', 2],
    ]);
  });

  it('the arrows move among its group’s layers, not past an end', () => {
    const { model, calls } = setup();
    expect(model.moveBy('a/l1', -1)).toBe(false);
    expect(model.moveBy('a/l1', 1)).toBe(true);
    expect(model.moveBy('b/l1', 1)).toBe(false);
    expect(model.moveBy('a/l3', 1)).toBe(false);
    expect(calls).toEqual([['move', 'a/l1', 1]]);
  });

  it('remove and clear are the host’s; Clear all is offered over one layer', () => {
    const { model, calls } = setup();
    model.remove('a/l2');
    model.clear();
    expect(calls).toEqual([['remove', 'a/l2'], ['clear']]);
    expect(model.canClear.value).toBe(true);
    expect(setup(items.slice(0, 1)).model.canClear.value).toBe(false);
  });
});
