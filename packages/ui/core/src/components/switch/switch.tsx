/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { type MaybeReactive, setAttr, watch } from '../../dom/index.js';
import { type Action, type ActionSource, actionName, isInert, readAction } from '../action/action.js';
import { workingLook } from '../working/working.js';
import { classes } from './_generated/switch.module.css.js';

/** What a switch turns: an action with a state (action §1), or a state with what a press asks. */
export type SwitchTurns =
  | {
      /**
       * What it turns, its `on` the action's. One that edits a value (`Transactions.action`, commands §4.8) stands at what
       * was asked at once, says that it is on its way, and pressed again turns back.
       */
      action: Action;
      /** Reads an `action` that names a command. */
      source?: ActionSource;
      on?: undefined;
      onChange?: undefined;
      busy?: undefined;
    }
  | {
      action?: undefined;
      source?: undefined;
      on: ReadonlyState<boolean>;
      onChange: (on: boolean) => void;
      /** What was asked is on its way: marked, and still pressable (action §5). */
      busy?: ReadonlyState<boolean>;
    };

export type SwitchProps = SwitchTurns & {
  /** Its name; with an `action`, by default the action's. */
  'aria-label'?: MaybeReactive<string>;
  'aria-labelledby'?: string;
  /** It says its row's state: always shown, never a hover's action (styles §8.5). */
  rowState?: boolean;
};

/** A switch: `role="switch"`, its `aria-checked` the state `on`; a press asks for the other one. */
export function Switch(props: SwitchProps): HTMLElement {
  const { action } = props;
  const reader = action && readAction(action, props.source);
  const now = reader && derive([...reader.sources], () => reader.now());
  const knob = (<span class={classes.knob} />) as HTMLElement;
  const el = (
    <button
      type="button"
      role="switch"
      class={classes.switch}
      aria-label={
        props['aria-label'] ?? (now && !props['aria-labelledby'] ? derive(now, (n) => n && actionName(n)) : undefined)
      }
      aria-labelledby={props['aria-labelledby']}
      data-row-state={props.rowState ? '' : undefined}
      onClick={() => (reader ? reader.press(el) : props.onChange!(!props.on!.value))}
    >
      {knob}
    </button>
  ) as HTMLElement;
  if (now)
    watch([now], () => {
      const n = now.value;
      const why = n?.reason ?? n?.failed;
      setAttr(el, 'hidden', !n);
      setAttr(el, 'aria-checked', String(!!n?.on));
      setAttr(el, 'aria-disabled', isInert(n) ? 'true' : undefined);
      setAttr(el, 'aria-description', why);
      setAttr(el, 'data-tip', why);
      setAttr(el, 'data-failed', !!n?.failed);
    });
  else watch([props.on!], () => setAttr(el, 'aria-checked', String(!!props.on!.value)));
  const busy = now ? derive(now, (n) => !!n?.busy) : props.busy;
  if (busy && (!reader || reader.sources.length))
    workingLook(el, { busy, slot: knob, ...(now ? { progress: derive(now, (n) => n?.progress) } : {}) });
  return el;
}
