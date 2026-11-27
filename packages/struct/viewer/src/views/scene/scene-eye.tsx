/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's eye (viewer › Scene › Tree): one for a row, the inspectors' headers and the Sequence node's tracks.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Icon } from '@molstar/ui/components/icon/icon';
import { Show } from '@molstar/ui/dom';

/** The eye: a ghost button that shows its state; a hidden one stays (a row state, not a hover). */
export function Eye(props: {
  visible: ReadonlyState<boolean>;
  label: ReadonlyState<string> | string;
  onClick(): void;
}) {
  return (
    <Button
      variant="ghost"
      size="xs"
      title={props.label}
      aria-label={props.label}
      rowState={derive(props.visible, (v) => !v)}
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
