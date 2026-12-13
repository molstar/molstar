/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Note, story, ThemePair } from '../../../_stories/support.js';
import { onCleanup } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import { type LayerItem, LayerListModel } from '../layer-list-model.js';
import { LayerList } from '../layer-row.js';

const meta: Meta = { title: 'Components/LayerRow' };
export default meta;

const initial: LayerItem[] = [
  { ref: 's/l1', kind: 'color', value: 0xedc948, where: 'S-102 A:7', group: 's' },
  { ref: 's/l2', kind: 'transparency', value: 0.4, where: 'S-102 A:10-17', group: 's' },
  { ref: 's/l3', kind: 'emissive', value: 0.25, where: 'S-102 B:1-9', group: 's' },
  {
    ref: 's/l4',
    kind: 'substance',
    value: { metalness: 0.2, roughness: 0.6, bumpiness: 0 },
    where: 'S-102',
    group: 's',
  },
  { ref: 's/l5', kind: 'color', value: 'clear', where: 'S-102 A:20', group: 's' },
];

/** The host's side, kept in state: what a command would do to the layers. */
function Demo() {
  const items = state<readonly LayerItem[]>(initial);
  const model = new LayerListModel(items.asReadonly, {
    update: (ref, value) => items.set(items.value.map((i) => (i.ref === ref ? { ...i, value } : i))),
    move: (ref, to) => {
      const list = items.value.filter((i) => i.ref !== ref);
      list.splice(to, 0, items.value.find((i) => i.ref === ref)!);
      items.set(list);
    },
    remove: (ref) => items.set(items.value.filter((i) => i.ref !== ref)),
    clear: () => items.set([]),
  });
  return (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      class="msui-surface"
      style="display: grid; gap: var(--msui-space-3); width: 340px; padding: var(--msui-space-3); border-radius: var(--msui-radius-lg);"
    >
      <LayerList model={model} />
      <Note>order: {derive(items.asReadonly, (l) => l.map((i) => i.ref).join(', '))}</Note>
    </div>
  );
}

/**
 * Applied layers: a color is a swatch that opens its picker, transparency and glow a slider, a material a button that
 * opens its three amounts; the target is the label, remove is always shown, the grip (on hover or focus) drags the row
 * and the arrows on it move it; Clear all under more than one. Light and dark.
 */
export const Layers: StoryObj = {
  render: () => story(() => <ThemePair>{() => <Demo />}</ThemePair>),
};
