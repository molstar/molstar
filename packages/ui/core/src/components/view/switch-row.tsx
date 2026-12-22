/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';
import type { Child, ElementProps, MaybeReactive } from '../../dom/index.js';
import { Switch } from '../switch/switch.js';
import { ViewRow } from './row.js';

/**
 * A row that turns a thing on or off (styles §8.5): a plain `ViewRow`, its label the row's width, a muted description
 * after it, what else trails (an action, a fold's toggle), then the switch at the end, always shown (it says the row's
 * state). One line, never a form's label column: a list of switches (behaviors, extensions) reads as a list.
 */
export function SwitchRow(
  props: {
    label: MaybeReactive<string>;
    description?: MaybeReactive<string>;
    /** Whether it is on: the switch's `aria-checked`. */
    on: ReadonlyState<boolean>;
    /** The person turned it: the state it is now asked to be (the element's own `onChange` is not offered). */
    onChange: (on: boolean) => void;
    /** Before the switch: an action, a fold's toggle. */
    trailing?: Child;
  } & Omit<ElementProps<HTMLDivElement>, 'class' | 'children' | 'onChange'>,
) {
  const { label, description, on, onChange, trailing, ...rest } = props;
  return (
    <ViewRow
      {...rest}
      plain
      label={label}
      description={description}
      trailing={
        <>
          {trailing ?? null}
          <Switch on={on} onChange={onChange} aria-label={label} rowState />
        </>
      }
    />
  );
}
