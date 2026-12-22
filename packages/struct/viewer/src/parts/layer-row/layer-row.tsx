/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// An applied style layer's row and the list of them (viewer › Layer row): the value as a picture or a control, the target
// as the label, remove always shown, reorder by drag and by the arrows. A view over `LayerListModel`.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { For, Show } from '@molstar/ui/dom';
import { ActionToolbar, Button } from '@molstar/ui/components/button/button';
import { ColorPicker, colorToHex } from '@molstar/ui/components/color/color-picker';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { Slider } from '@molstar/ui/components/field/slider';
import { Popover } from '@molstar/ui/components/popover/popover';
import { reorderRows } from '@molstar/ui/components/reorder/drag-to-reorder';
import { ReorderGrip } from '@molstar/ui/components/reorder/reorder-grip';
import { ColorTile } from '@molstar/ui/components/swatches/swatches';
import { ViewRow } from '@molstar/ui/components/view/row';
import { classes } from './_generated/layer-row.module.css.js';
import {
  type LayerItem,
  type LayerListModel,
  type LayerValueEdit,
  layerEditor,
  layerWords,
  MaterialParts,
  type Material,
} from './layer-list-model.js';

const KindIcons: Readonly<Record<string, string>> = {
  transparency: 'paintbrush',
  emissive: 'sun',
  substance: 'sparkles',
};

/** A 0 to 1 amount as a quiet slider, in whole percents (the row's words say it). */
function AmountSlider(props: {
  label: string;
  value: ReadonlyState<number>;
  edit: LayerValueEdit;
  onChange(amount: number): void;
}) {
  return (
    <Slider
      class={classes.amount}
      number={false}
      min={0}
      max={100}
      step={1}
      unit="%"
      aria-label={props.label}
      value={derive(props.value, (v) => Math.round(v * 100))}
      onChange={(v) => props.onChange(v / 100)}
      gesture={props.edit.gesture}
    />
  );
}

/** The material's three amounts, in a popover from the row's edit button. */
function MaterialPopover(props: {
  edit: LayerValueEdit;
  item: ReadonlyState<LayerItem>;
  anchor: HTMLElement;
  onClose(refocus?: boolean): void;
}) {
  const { edit, item } = props;
  return (
    <Popover anchor={props.anchor} onClose={props.onClose} title="Material" align="end">
      <div class={classes.material}>
        {MaterialParts.map(([part, label]) => (
          <ViewRow
            plain
            label={label}
            trailing={
              <AmountSlider
                label={label}
                edit={edit}
                value={derive(item, (i) => (i.value as Material)[part])}
                onChange={(v) => edit.setMaterial(part, v)}
              />
            }
          />
        ))}
      </div>
    </Popover>
  );
}

/** One layer's row: the model's item by `ref`, followed in place (a new value changes the row, never remakes it). */
export function LayerRow(props: { model: LayerListModel; layer: string }) {
  const { model } = props;
  const ref = props.layer;
  const find = (items: readonly LayerItem[]) => items.find((i) => i.ref === ref);
  // the layer's last words while the list drops it (the row is gone a moment after)
  let last = find(model.items.value)!;
  const item = derive(model.items, (items) => (last = find(items) ?? last));
  const edit = model.edit(ref);
  const editor = derive(item, (i) => layerEditor(i.kind, i.value));
  // The anchor of the open popover (the color tile, or the material's edit button).
  const open = new State<HTMLElement | undefined>(undefined);
  const toggle = (e: MouseEvent) => open.set(open.value ? undefined : (e.currentTarget as HTMLElement));
  const icon = derive(editor, (e) =>
    e === 'color' ? (
      <ColorTile
        colors={derive(item, (i) => [colorToHex(i.value as number)])}
        label="Color"
        expanded={derive(open, (a) => !!a)}
        onClick={toggle}
      />
    ) : (
      <Icon name={(KindIcons[item.value.kind] ?? 'paintbrush') as IconName} />
    ),
  );
  return (
    <ViewRow
      data-id={ref}
      icon={icon as never}
      label={derive(item, (i) => i.where)}
      description={derive(item, (i) => layerWords(i.kind, i.value))}
      trailing={
        <>
          <Show when={derive(editor, (e) => (e === 'amount' ? e : undefined))}>
            {() => (
              <AmountSlider
                label={`${layerWords(item.value.kind, 0).split(' ')[0]} of ${item.value.where}`}
                edit={edit}
                value={derive(item, (i) => i.value as number)}
                onChange={(v) => edit.setAmount(v)}
              />
            )}
          </Show>
          <Show when={derive(editor, (e) => (e === 'material' ? e : undefined))}>
            {() => (
              <Button
                variant="ghost"
                size="xs"
                icon={<Icon name="sliders-horizontal" />}
                title="Edit material"
                aria-expanded={derive(open, (a) => !!a)}
                onClick={toggle}
              />
            )}
          </Show>
          <ReorderGrip
            label={derive(item, (i) => `Move ${i.where}`)}
            onStep={(delta) => model.moveBy(ref, delta) && ref}
          />
          <Button variant="ghost" size="xs" icon={<Icon name="x" />} title="Remove" onClick={() => model.remove(ref)} />
          <Show when={open}>
            {(anchor) =>
              editor.value === 'color' ? (
                <Popover
                  anchor={anchor}
                  onClose={(refocus) => closeTo(open, anchor, refocus)}
                  title="Color"
                  align="start"
                >
                  <div class="msui-block">
                    <ColorPicker
                      value={derive(item, (i) => i.value as number)}
                      onChange={(c) => edit.setColor(c)}
                      gesture={edit.gesture}
                    />
                  </div>
                </Popover>
              ) : (
                <MaterialPopover
                  edit={edit}
                  item={item}
                  anchor={anchor}
                  onClose={(refocus) => closeTo(open, anchor, refocus)}
                />
              )
            }
          </Show>
        </>
      }
    />
  );
}

function closeTo(open: State<HTMLElement | undefined>, anchor: HTMLElement, refocus?: boolean) {
  open.set(undefined);
  if (refocus) anchor.focus();
}

/**
 * The list: a row per layer, in order (drag by the grip, or the arrows on it), Clear all under more than one. Its rows
 * carry `data-id` (the layer's ref), the list `data-layers`.
 */
export function LayerList(props: {
  model: LayerListModel;
  class?: string;
  /** Its Clear all under the rows (default); false where the host puts it elsewhere (Selection's Color: its footer). */
  clearAll?: boolean;
}) {
  const { model } = props;
  return (
    <div
      class={props.class}
      data-layers=""
      ref={(el: HTMLElement) => reorderRows(el, '[data-grip]', (id, index) => model.move(id, index))}
    >
      {/* the refs, not the items: a row follows its layer's new value in place (`For` makes a changed item again) */}
      <For each={derive(model.items, (l) => l.map((i) => i.ref))} by={(r) => r}>
        {(ref) => <LayerRow model={model} layer={ref} />}
      </For>
      <Show when={props.clearAll === false ? undefined : model.canClear}>
        {() => (
          <ActionToolbar
            label="Layers"
            actions={[{ id: 'clear', label: 'Clear all', icon: 'trash-2', labelled: true, run: () => model.clear() }]}
          />
        )}
      </Show>
    </div>
  );
}
