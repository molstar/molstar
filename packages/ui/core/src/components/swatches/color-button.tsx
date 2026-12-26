/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { type MaybeReactive, setAttr, Show, watch } from '../../dom/index.js';
import { held } from '../../state.js';
import { ColorPicker, type ColorPickerProps, colorToHex } from '../color/color-picker.js';
import { Popover } from '../popover/popover.js';
import { workingLook } from '../working/working.js';
import { classes } from './_generated/swatches.module.css.js';
import { ColorTile } from './swatches.js';

export interface ColorButtonProps extends ColorPickerProps {
  /** What the color is of ("Color of 2Fo-Fc"): the tile's name, its tooltip and the picker's heading. */
  label: MaybeReactive<string>;
  /** Its paint in place of the value's (a theme's colors, a gradient). */
  colors?: MaybeReactive<readonly string[]>;
  /** The last pick is on its way, and why it did not come about (action §5; `Transactions.field` gives both). */
  busy?: MaybeReactive<boolean>;
  failed?: MaybeReactive<string | undefined>;
  class?: string;
}

/**
 * A color that is set where it stands (styles §8.5), in a row as in a form: a `ColorTile` whose press opens its
 * `ColorPicker` in a popover. A drag across the picker is one edit (`gesture`, field §3); with `Transactions.field`
 * spread on it, one step, shown at once and put back when it fails. In a row, nothing pressed in it is the row's; its
 * keys go on (the page's Undo), a control's that a tree leaves to it.
 */
export function ColorButton(props: ColorButtonProps) {
  const { label, colors, busy, failed, class: cls, ...picker } = props;
  const open = new State<HTMLElement | undefined>(undefined);
  const close = () => open.set(undefined);
  const value = held(picker.value, 0);
  const several = held(picker.several, false);
  const why = held(failed, undefined);
  const name = held(label, '');
  const tile = (
    <ColorTile
      colors={colors ?? derive([value, several], (v, no) => (no ? ['var(--msui-control-active)'] : [colorToHex(v)]))}
      label={label}
      expanded={derive(open, (a) => !!a)}
      onClick={(e) => open.set(open.value ? undefined : (e.currentTarget as HTMLElement))}
      {...(cls ? { class: cls } : {})}
    />
  ) as HTMLElement;
  if (busy !== undefined) workingLook(tile, { busy: derive(held(busy, false), Boolean) });
  if (failed !== undefined)
    watch([why, name], () => {
      setAttr(tile, 'data-failed', !!why.value);
      setAttr(tile, 'aria-description', why.value);
      setAttr(tile, 'data-tip', why.value ?? name.value);
    });
  const own = (e: Event) => e.stopPropagation();
  return (
    <span class={classes.colorButton} onClick={own} onDblClick={own}>
      {tile}
      <Show when={open}>
        {(anchor) => (
          <Popover anchor={anchor} onClose={close} title={label} align="start">
            <div class="msui-block">
              <ColorPicker {...picker} />
            </div>
          </Popover>
        )}
      </Show>
    </span>
  );
}
