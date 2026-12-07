/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's eye (viewer › Scene › Tree): one for a row, the inspectors' headers and the Sequence node's tracks.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Icon } from '@molstar/ui/components/icon/icon';
import { Show } from '@molstar/ui/dom';

const nameState = (l: ReadonlyState<string> | string): ReadonlyState<string> =>
  typeof l === 'string' ? new State(l) : l;

/**
 * The eye: a ghost button that shows its state; a hidden one stays (a row state, not a hover). A pressed toggle named by
 * what it does, "Hide <name>" while shown and "Show <name>" while hidden (pressed), as a legend's eye.
 */
export function Eye(props: {
  visible: ReadonlyState<boolean>;
  name: ReadonlyState<string> | string;
  onClick(): void;
  /** Why it cannot be pressed now: disabled, the reason its tip (an unavailable row's: ui tree spec §4). */
  disabled?: ReadonlyState<string | undefined>;
  /** Its run under way (ui's `Pending`, styles §8.5): a spinner in its place, disabled, `aria-busy`. */
  busy?: ReadonlyState<boolean>;
}) {
  const why = props.disabled;
  const label = derive([props.visible, nameState(props.name)], (v, n) => `${v ? 'Hide' : 'Show'} ${n}`);
  return (
    <Button
      variant="ghost"
      size="xs"
      title={why ? derive([why, label], (r, l) => r ?? l) : label}
      {...(why ? { disabled: derive(why, (r) => r !== undefined) } : {})}
      aria-label={label}
      pressed={derive(props.visible, (x) => !x)}
      rowState={derive(props.visible, (v) => !v)}
      busy={props.busy}
      onClick={(e: MouseEvent) => {
        e.stopPropagation();
        props.onClick();
      }}
      icon={
        <Show when={props.visible} fallback={() => <Icon name="eye-off" />}>
          {() => <Icon name="eye" />}
        </Show>
      }
    />
  );
}
