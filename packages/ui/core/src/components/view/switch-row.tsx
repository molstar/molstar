/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import type { Child, ElementProps, MaybeReactive } from '../../dom/index.js';
import { held } from '../../state.js';
import { readAction } from '../action/action.js';
import { Switch, type SwitchTurns } from '../switch/switch.js';
import { ViewRow } from './row.js';

/**
 * A row that turns a thing on or off (styles §8.5): a plain `ViewRow`, its label the row's width, a muted description
 * after it, what else trails (an action, a fold's toggle), then the switch at the end, always shown (it says the row's
 * state). It turns an `action`, or `on` with `onChange`. One line, never a form's label column: a list of switches (behaviors, extensions) reads as a list.
 */
export function SwitchRow(
  props: {
    label: MaybeReactive<string>;
    /** What it does or runs on; while its action's last press failed, why in its place (action §5). */
    description?: MaybeReactive<string>;
    /** Before the switch: an action, a fold's toggle. */
    trailing?: Child;
  } & SwitchTurns &
    Omit<ElementProps<HTMLDivElement>, 'class' | 'children' | 'onChange'>,
) {
  const { label, description, on, onChange, busy, action, source, trailing, ...rest } = props;
  const turns = (action ? { action, source } : { on, onChange, busy }) as SwitchTurns;
  const reader = action && readAction(action, source);
  const failed = reader?.sources.length ? derive([...reader.sources], () => reader.now()?.failed) : undefined;
  return (
    <ViewRow
      {...rest}
      plain
      label={label}
      description={failed ? derive([failed, held(description, '')], (f, d) => f ?? d) : description}
      data-failed={failed && derive(failed, (f) => (f ? '' : undefined))}
      trailing={
        <>
          {trailing ?? null}
          <Switch {...turns} aria-label={label} rowState />
        </>
      }
    />
  );
}
