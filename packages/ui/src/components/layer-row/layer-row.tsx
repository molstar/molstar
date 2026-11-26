/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// An applied style layer's row and the list of them (layer-row spec): the value as a picture or a control, the target
// as the label, remove always shown, reorder by drag and by the arrows. A view over `LayerListModel`.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { bind, For, Show, setStyle } from '../../dom/index.js';
import { Button } from '../button/button.js';
import { ColorPicker, colorToHex } from '../color/color-picker.js';
import { Icon, type IconName } from '../icon/icon.js';
import { frameInput, setValue } from '../params/number-input.js';
import { classes as formClasses } from '../params/_generated/params-form.module.css.js';
import { Popover } from '../popover/popover.js';
import { reorderRows } from '../reorder/drag-to-reorder.js';
import { ColorTile } from '../swatches/swatches.js';
import { ViewRow } from '../../shell/view-frame.js';
import { classes } from './_generated/layer-row.module.css.js';
import {
  type LayerItem,
  type LayerListModel,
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

/** Makes the presses of a control one gesture: from the press to the release anywhere (a drag out of the control). */
function holdGesture(model: LayerListModel) {
  model.beginGesture();
  const end = () => {
    window.removeEventListener('pointerup', end, true);
    window.removeEventListener('pointercancel', end, true);
    model.endGesture();
  };
  window.addEventListener('pointerup', end, true);
  window.addEventListener('pointercancel', end, true);
}

/** A 0 to 1 amount as a quiet slider (percent steps); a drag publishes once a frame. */
function AmountSlider(props: {
  label: string;
  value: ReadonlyState<number>;
  model: LayerListModel;
  /** `gesture`: the one the input came in (the publish is a frame later, the release may be before it). */
  onInput(amount: number, gesture: string | undefined): void;
}) {
  const percent = (v: number) => Math.round(v * 100);
  const drag = frameInput<{ v: number; gesture: string | undefined }>(
    (o) => props.onInput(o.v / 100, o.gesture),
    (o) => o.v === percent(props.value.value),
  );
  const range = (
    <input
      class={formClasses.range}
      type="range"
      min="0"
      max="100"
      step="1"
      aria-label={props.label}
      onPointerDown={() => holdGesture(props.model)}
      onInput={(e: Event) =>
        drag({ v: Number((e.currentTarget as HTMLInputElement).value), gesture: props.model.gesture })
      }
    />
  ) as HTMLInputElement;
  bind(props.value, (v) => {
    setValue(range, percent(v));
    setStyle(range, '--msui-params-progress', `${percent(v)}%`);
    range.setAttribute('aria-valuetext', `${percent(v)} %`);
  });
  return <span class={classes.amount}>{range}</span>;
}

/** The material's three amounts, in a popover from the row's edit button. */
function MaterialPopover(props: {
  model: LayerListModel;
  item: ReadonlyState<LayerItem>;
  anchor: HTMLElement;
  onClose(refocus?: boolean): void;
}) {
  const { model, item } = props;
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
                model={model}
                value={derive(item, (i) => (i.value as Material)[part])}
                onInput={(v, g) => model.setMaterial(item.value.ref, part, v, g)}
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
  const moveKey = (e: KeyboardEvent) => {
    if (e.key !== 'ArrowUp' && e.key !== 'ArrowDown') return;
    e.preventDefault();
    const grip = e.currentTarget as HTMLElement;
    const list = grip.closest<HTMLElement>('[data-layers]');
    if (!model.moveBy(ref, e.key === 'ArrowUp' ? -1 : 1)) return;
    // the row is moved in the list: the focus goes back to its grip
    queueMicrotask(() => list?.querySelector<HTMLElement>(`[data-id="${CSS.escape(ref)}"] [data-grip]`)?.focus());
  };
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
                model={model}
                value={derive(item, (i) => i.value as number)}
                onInput={(v, g) => model.setAmount(ref, v, g)}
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
          <button
            type="button"
            class={classes.grip}
            data-grip=""
            data-tip="Drag to reorder, or press the up and down arrows"
            aria-label={derive(item, (i) => `Move ${i.where}`)}
            onKeyDown={moveKey}
          >
            <Icon name="grip-vertical" />
          </button>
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
                  <div class="msui-block" onPointerDown={() => holdGesture(model)}>
                    <ColorPicker
                      value={derive(item, (i) => i.value as number)}
                      onChange={(c) => model.setColor(ref, c)}
                    />
                  </div>
                </Popover>
              ) : (
                <MaterialPopover
                  model={model}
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
export function LayerList(props: { model: LayerListModel; class?: string }) {
  const { model } = props;
  return (
    <div
      class={props.class ? `msui-list ${props.class}` : 'msui-list'}
      data-layers=""
      ref={(el: HTMLElement) => reorderRows(el, '[data-grip]', (id, index) => model.move(id, index))}
    >
      {/* the refs, not the items: a row follows its layer's new value in place (`For` makes a changed item again) */}
      <For each={derive(model.items, (l) => l.map((i) => i.ref))} by={(r) => r}>
        {(ref) => <LayerRow model={model} layer={ref} />}
      </For>
      <Show when={model.canClear}>
        {() => (
          <Button variant="ghost" size="xs" onClick={() => model.clear()}>
            Clear all
          </Button>
        )}
      </Show>
    </div>
  );
}
