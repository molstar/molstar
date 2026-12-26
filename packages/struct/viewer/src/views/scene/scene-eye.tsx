/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's eye (viewer › Scene › Tree): one for a row, the inspectors' headers and the Sequence node's tracks.

import { derive, isState, type ReadonlyState, State } from '@molstar/core/reactive';
import type { OwnAction } from '@molstar/ui/components/action/action';
import { Button } from '@molstar/ui/components/button/button';

interface EyeName {
  /** What it shows or hides ("Polymer"). */
  name: ReadonlyState<string> | string;
  /** Why it cannot be pressed now, its tip and its description (an unavailable row's: ui tree spec §4). */
  reason?: ReadonlyState<string | undefined>;
}

/** An eye of the key it edits (`Transactions.action`): at what was asked at once, turned back by a press on its way. */
interface EyeAction extends EyeName {
  action: OwnAction;
}

/** An eye of a state no key edits. */
interface EyePress extends EyeName {
  action?: undefined;
  visible: ReadonlyState<boolean>;
  onClick(): void;
}

/**
 * The eye: a ghost button that shows its state; a hidden one stays (a row state, not a hover). A toggle of one name,
 * "Visibility of <name>", pressed while shown (`aria-pressed` the state alone), as a legend's eye (ui's legend §1).
 */
export function Eye(props: EyeAction | EyePress) {
  const { name, reason } = props;
  const own: OwnAction = props.action ?? { label: '', on: props.visible, run: () => props.onClick() };
  const on = (isState(own.on) ? own.on : new State(!!own.on)) as ReadonlyState<boolean>;
  return (
    <Button
      variant="ghost"
      size="xs"
      action={{
        ...own,
        label: isState(name) ? derive(name, (n) => `Visibility of ${n}`) : `Visibility of ${name}`,
        icon: derive(on, (v) => (v ? 'eye' : 'eye-off')),
        ...(reason ? { reason } : {}),
      }}
      data-eye=""
      rowState={derive(on, (v) => !v)}
      // the row under it is not picked too
      onClick={(e: MouseEvent) => e.stopPropagation()}
    />
  );
}
