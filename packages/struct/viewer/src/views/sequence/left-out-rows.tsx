/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The band's tracks left out (viewer › Sequence, Left out): why, and the issue's own Retry, where the track would be.

import type { ReadonlyState } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Pending } from '@molstar/ui/components/button/pending';
import { For } from '@molstar/ui/dom';
import { defineStyles } from '@molstar/ui/styles/registry';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { TrackLeftOut } from '@molstar/struct-plugin/default';
import { asPerson } from '../run-options.js';

defineStyles(
  'struct-viewer/sequence-left-out',
  `@layer msui.components {
  /* the band's own surface goes on under them */
  [data-struct-sequence-left-out] {
    background: var(--msui-bg);
  }
  [data-left-out-track] {
    display: flex;
    align-items: center;
    gap: var(--msui-space-2);
    color: var(--msui-text-muted);
    font: var(--msui-text-sm) / var(--msui-leading-sm) var(--msui-font-sans);
  }
  [data-left-out-track] > span {
    min-width: 0;
    overflow: hidden;
    text-overflow: ellipsis;
    white-space: nowrap;
  }
}`,
);

export function LeftOutRows(props: { plugin: StructPlugin; left: ReadonlyState<readonly TrackLeftOut[]> }) {
  const run = (a: NonNullable<TrackLeftOut['issue']['action']>) => asPerson(props.plugin)(a.command, a.params);
  const pending = new Pending();
  return (
    <For each={props.left} by={(l) => `${l.structure}/${l.track}/${l.issue.message}`}>
      {({ track, issue: { message, action } }) => (
        <div data-left-out-track={track}>
          <span data-tip-overflow="" title={message}>
            {message}
          </span>
          {action ? (
            <Button
              size="xs"
              labelled
              action={pending.action(track, {
                label: action.label,
                icon: 'refresh-cw',
                run: async () => void (await run(action)),
              })}
            />
          ) : null}
        </div>
      )}
    </For>
  );
}
