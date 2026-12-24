/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';
import { Icon } from '../../components/icon/icon.js';
import { For } from '../../dom/index.js';

// An app's own chips in the stage's bottom centre (stage §2, who yields): a `data-msui-chips` whose children are cut to
// their own `min-width` and no more, here a ✕ and six characters.

const chip =
  'display: inline-flex; flex: 0 1 auto; align-items: center; min-width: calc(2 * var(--msui-space-1) + 2 * var(--msui-space-2) + var(--msui-row) + 6ch); height: var(--msui-header); padding-inline: var(--msui-space-1); border-radius: var(--msui-radius-lg); background: var(--msui-surface-raised); box-shadow: var(--msui-shadow-float); color: var(--msui-text); font-size: var(--msui-text-md); white-space: nowrap;';
const plain = 'border: 0; background: none; color: inherit; font: inherit; cursor: pointer;';
const words = 'overflow: hidden; text-overflow: ellipsis;';

/** Chips, each with its ✕ (`clear`). A chip the stage hides is `hidden`: its `display` gives way to that. */
export function DemoChips(props: { chips: ReadonlyState<readonly string[]>; clear(label: string): void }) {
  return (
    <div data-msui-chips="" style="display: flex; justify-content: flex-end; gap: var(--msui-space-2); min-width: 0;">
      <style>{'[data-demo-chip][hidden] { display: none !important; }'}</style>
      <For each={props.chips} by={(c) => c}>
        {(label) => (
          <span data-demo-chip="" style={chip}>
            <button
              type="button"
              data-tip-overflow=""
              style={`${plain} display: inline-flex; min-width: 0; padding: 0 var(--msui-space-2);`}
            >
              <span data-tip-part="" style={words}>
                {label}
              </span>
            </button>
            <button
              type="button"
              aria-label={`Clear ${label}`}
              style={`${plain} display: grid; flex: none; place-items: center; width: var(--msui-row); height: var(--msui-row); padding: 0;`}
              onClick={() => props.clear(label)}
            >
              <Icon name="x" />
            </button>
          </span>
        )}
      </For>
    </div>
  );
}
