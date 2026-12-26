/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type Child, effect, For, Show, setAttr, setStyle, setText, uniqueId, watch } from '../../dom/index.js';
import { ParamsFormModel } from '../params-form.js';
import { state } from '../../state.js';
import { Button } from '../../components/button/button.js';
import { colorWords } from '@molstar/core/util/color/names';
import { colorToHex } from '../../components/color/color-picker.js';
import { Icon } from '../../components/icon/icon.js';
import { classes } from './_generated/params-form.module.css.js';
import { Row } from '../../components/field/row.js';
import type { FieldBinding } from '../../components/field/field-binding.js';
import type { ParamsFormLabels } from './labels.js';
import { type FormOptions, Nested, type Place } from './params-place.js';
import { FormRows } from './params-rows.js';
import { PresetsButton, presetIndex } from './presets.js';
import { writeCutText } from '../../components/cut-text/cut.js';
import { CutText } from '../../components/cut-text/cut-text.js';

/**
 * An object list (a list of like things: a volume's channels, a set of points): the count on the value column, Add and
 * Presets at the row's end; the items under it a level deeper, each a row of its label (edit and remove on hover; its
 * form unfolds under it, a level deeper again).
 */
export function ObjectListRow(props: {
  head: Child;
  label: string;
  param: PD.ObjectList<any>;
  binding: FieldBinding<unknown[] | undefined>;
  place: Place;
}) {
  const { param, binding, place } = props;
  const presets = param.presets;
  const items = derive(binding.value, (v) => v ?? []);
  const replace = (i: number, item: unknown) => {
    const list = [...(binding.value.value ?? [])];
    list[i] = item;
    binding.set(list);
  };
  const count = document.createTextNode('');
  watch([items], () => {
    const n = items.value.length;
    setText(count, place.labels.items(n));
  });
  return (
    <>
      <Row head={props.head}>
        <span class={classes.count}>{count}</span>
        <Button
          variant="ghost"
          size="sm"
          title={place.labels.addTo(props.label)}
          icon={<Icon name="plus" />}
          onClick={() => binding.set([...(binding.value.value ?? []), param.ctor()])}
        />
        {presets ? (
          <PresetsButton
            label={props.label}
            labels={place.labels}
            presets={() => presets}
            current={derive(binding.value, (v) => presetIndex(presets, v))}
            onPick={(v) => binding.set(v)}
          />
        ) : null}
      </Row>
      <Nested level={place.level + 1}>
        <For each={derive(items, (l) => l.map((_, i) => i))}>
          {(i) => (
            <ObjectListItem
              param={param}
              binding={binding}
              index={i}
              replace={replace}
              level={place.level + 1}
              labels={place.labels}
              options={place.options}
            />
          )}
        </For>
      </Nested>
    </>
  );
}

/** An item's color, as its summary shows it: the element's first color param. */
function colorKeyOf(element: PD.Params): string | undefined {
  for (const [k, p] of Object.entries(element)) if (p.type === 'color') return k;
  return undefined;
}

/** A label that is a color written raw (`0xffffff`, `#ffffff`): read as a color row reads it. */
const RawColor = /^(0x|#)[0-9a-f]{6}$/i;

/**
 * An item's summary: its label; with a color, the swatch before it, and a label that is only the
 * color written raw shows its name or hex, the way a color row does. Why: `0xffffff` says nothing a person reads.
 */
export function itemSummary(param: PD.ObjectList<any>, item: unknown): { label: string; color?: number } {
  if (item === undefined) return { label: '' };
  const label = param.getLabel(item);
  const key = colorKeyOf(param.element);
  const color = key ? ((item as Record<string, unknown>)[key] as number | undefined) : undefined;
  if (typeof color !== 'number') return { label };
  return { label: RawColor.test(label.trim()) ? colorWords(color) : label, color };
}

function ObjectListItem(props: {
  param: PD.ObjectList<any>;
  binding: FieldBinding<unknown[] | undefined>;
  index: number;
  replace: (i: number, item: unknown) => void;
  level: number;
  labels: ParamsFormLabels;
  options: FormOptions;
}) {
  const { param, binding, index } = props;
  const open = state(false);
  // The item at this index now (the entries are by index: a list changed elsewhere puts another item here).
  const item = derive(binding.value, (v) => v?.[index]);
  const labelText = (<CutText text="" class={classes.itemLabel} />) as HTMLElement;
  const swatch = colorKeyOf(param.element) ? ((<span class={classes.swatch} />) as HTMLElement) : null;
  const edit = (
    <Button
      variant="ghost"
      size="sm"
      class={classes.itemAction}
      title={props.labels.edit}
      icon={<Icon name="sliders-horizontal" />}
      onClick={(e) => {
        e.stopPropagation();
        open.set(!open.value);
      }}
    />
  ) as HTMLElement;
  const root = (
    <div class={classes.item}>
      {/* A click anywhere on the row opens or closes the item's params (the sliders say so; remove does not). */}
      <div class={classes.itemRow} onClick={() => open.set(!open.value)}>
        {swatch}
        {labelText}
        {edit}
        <Button
          variant="ghost"
          size="sm"
          class={classes.itemAction}
          title={props.labels.remove}
          icon={<Icon name="x" />}
          onClick={(e) => {
            e.stopPropagation();
            binding.set((binding.value.value ?? []).filter((_, j) => j !== index));
          }}
        />
      </div>
      <Show when={open} reveal>
        {() => {
          // The item's own form: each change replaces the item in the list (a new list: the state stores it as is). It
          // follows the item at its index: a list changed elsewhere (a remove, a preset, a load) loads the item now
          // there, so the form shows it and its edits replace it, not another; its own edit (the item it just put
          // there) loads nothing.
          let shown = item.value;
          const form = new ParamsFormModel(param.element, shown as any, {
            onChange: (v) => {
              shown = v;
              props.replace(index, v);
            },
            // a drag in the item is one edit of the list's
            ...(binding.gesture ? { gesture: binding.gesture } : {}),
          });
          effect(item, (v) => {
            if (v === shown || v === undefined) return;
            shown = v;
            form.load(v as any);
          });
          return (
            <Nested level={props.level + 1}>
              <FormRows
                form={form}
                level={props.level + 1}
                labels={props.labels}
                options={{ ...props.options, formId: uniqueId('msui-form') }}
              />
            </Nested>
          );
        }}
      </Show>
    </div>
  ) as HTMLElement;
  // The item's label only: a change of another item in the list wakes this watch no further.
  const label = derive(
    item,
    (v) => itemSummary(param, v),
    (a, b) => a.label === b.label && a.color === b.color,
  );
  watch([label, open], () => {
    writeCutText(labelText, label.value.label);
    if (swatch && label.value.color !== undefined) setStyle(swatch, 'background', colorToHex(label.value.color));
    setAttr(root, 'data-open', open.value);
    setAttr(edit, 'aria-expanded', String(open.value));
  });
  return root;
}
