/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas that could not be made (viewer › Ports › Canvas host): the stage says why, with Retry, for as long as
// there is none (`plugin.canvas` `failed`). Over the stage, not on the status line: what is posted there is replaced by
// the next message, and an empty stage says nothing.

import { derive } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Icon } from '@molstar/ui/components/icon/icon';
import { ViewError } from '@molstar/ui/components/view/blocks';
import { Show } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import { canvasMessage } from './canvas-words.js';

export function CanvasMessage(props: { plugin: StructPlugin; retry: () => void }) {
  return (
    <Show when={derive(props.plugin.canvas, (c) => (c.status === 'failed' ? c.error : undefined))}>
      {(error) => (
        <div data-canvas-failed="" style="display: grid; place-items: center; height: 100%; pointer-events: none;">
          <div style="max-width: calc(120 * var(--msui-unit)); pointer-events: auto;">
            <ViewError
              action={
                <Button size="sm" icon={<Icon name="refresh-cw" />} onClick={props.retry}>
                  Retry
                </Button>
              }
            >
              {canvasMessage(error)}
            </ViewError>
          </div>
        </div>
      )}
    </Show>
  );
}
