// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What Shift and Mod do on a press (viewer › Scene › Tree, viewer › Selection), recorded before the lists moved onto
// ui's selection grammar, so the move keeps them: no Struct* list picks many (Scene's tree picks one row: Shift and Mod
// pick the pressed row alone, a second press unpicks); on the canvas Shift extends and Mod toggles (the plugin's
// bindings, the app's: a canvas has no order to range over).

import { bindingFor, DefaultBindings } from '@molstar/struct-plugin/events/bindings';
import { flush } from '@molstar/ui/dom';
import { describe, expect, it } from 'vitest';
import { sceneView } from './scene-view-fixture.js';

const S = sceneView();
const { open, scene, settle, rowOfNode, nodeOf } = S;

const press = async (row: HTMLElement, init: MouseEventInit = {}) => {
  row.dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true, detail: 1, ...init }));
  flush();
  await settle();
};
const picked = () =>
  [...scene().querySelectorAll<HTMLElement>('[role="treeitem"][aria-selected="true"]')].map(
    (r) => r.querySelector<HTMLElement>('[data-scene-key]')?.dataset.sceneKey,
  );

describe('Scene’s tree picks one', () => {
  it('Shift and Mod on another row pick it alone; the tree is not multiselectable', async () => {
    await open();
    const structure = nodeOf('structure').id;
    const component = nodeOf('component').id;
    await press(rowOfNode(structure));
    expect(picked()).toEqual([structure]);
    await press(rowOfNode(component), { shiftKey: true });
    expect(picked()).toEqual([component]);
    await press(rowOfNode(structure), { ctrlKey: true });
    expect(picked()).toEqual([structure]);
    await press(rowOfNode(component), { metaKey: true });
    expect(picked()).toEqual([component]);
    expect(scene().querySelector('[role="tree"]')!.hasAttribute('aria-multiselectable')).toBe(false);
    // the plugin's selection is not the tree's: nothing selected by a press on a row
    expect(S.plugin.models.selection.summary.value.empty).toBe(true);
  });
});

describe('the canvas: Shift extends, Mod toggles (the plugin’s bindings)', () => {
  const table = new Map(Object.entries(DefaultBindings));
  const mods = (m: { shift?: boolean; mod?: boolean }) => ({
    shift: !!m.shift,
    alt: false,
    control: !!m.mod,
    meta: false,
  });
  const target = { select: { address: 'A:1' } } as never;
  it('in both modes, on the canvas and every surface', () => {
    for (const mode of ['interact', 'select']) {
      for (const surface of ['canvas', 'scene', 'sequence']) {
        const g = (m: { shift?: boolean; mod?: boolean }) =>
          bindingFor(table, { surface, gesture: 'click', modifiers: mods(m), target } as never, mode);
        expect(g({ shift: true })).toBe('selection.extend');
        expect(g({ mod: true })).toBe('selection.toggle');
      }
    }
  });
});
