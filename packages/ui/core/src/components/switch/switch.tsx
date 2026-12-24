/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';
import { type MaybeReactive, setAttr, watch } from '../../dom/index.js';
import { classes } from './_generated/switch.module.css.js';

/** A switch: `role="switch"`, its `aria-checked` the state `on`; a press asks for the other one (`onChange`). */
export function Switch(props: {
  on: ReadonlyState<boolean>;
  onChange: (on: boolean) => void;
  'aria-label'?: MaybeReactive<string>;
  'aria-labelledby'?: string;
  /** It says its row's state: always shown, never a hover's action (styles §8.5). */
  rowState?: boolean;
}): HTMLElement {
  const el = (
    <button
      type="button"
      role="switch"
      class={classes.switch}
      aria-label={props['aria-label']}
      aria-labelledby={props['aria-labelledby']}
      data-row-state={props.rowState ? '' : undefined}
      onClick={() => props.onChange(!props.on.value)}
    >
      <span class={classes.knob} />
    </button>
  ) as HTMLElement;
  watch([props.on], () => setAttr(el, 'aria-checked', String(!!props.on.value)));
  return el;
}
