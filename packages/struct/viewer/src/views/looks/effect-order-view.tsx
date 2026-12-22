/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The effects' order in Settings (viewer › Looks › Canvas settings, What the canvas draws): one row, Effect order, its
// control a disclosure opening the list of the chain's effects under it, first to run at the top; the list is ui's
// reorder (viewer › Visual language › Reordering): a row dragged by its grip, the grip's up and down arrows a place at a
// time, the focus kept on the moved row's grip. Its model is `EffectOrderModel` (`effect-order.ts`).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import type { ParamEditor } from '@molstar/ui/components/params/params-editors';
import { reorderRows } from '@molstar/ui/components/reorder/drag-to-reorder';
import { ReorderGrip } from '@molstar/ui/components/reorder/reorder-grip';
import { For, uniqueId } from '@molstar/ui/dom';
import { ViewRow } from '@molstar/ui/components/view/row';
import type { EffectOrderModel } from './effect-order.js';

/** The row's control (an editor on its value column) and the list it opens: one pair per drawn form. */
export interface EffectOrderParts {
  /** Whether the list is open. */
  readonly open: State<boolean>;
  /** The id of the list (the control's `aria-controls`). */
  readonly listId: string;
  /** The row's control: the disclosure, saying how many effects run. */
  readonly editor: ParamEditor;
}

/** The disclosure for `model`'s list: closed at first. */
export function effectOrderParts(model: EffectOrderModel): EffectOrderParts {
  const open = new State(false);
  const listId = uniqueId('effect-order');
  const count = derive(model.items, (l) => (l.length === 1 ? '1 effect' : `${l.length} effects`));
  const editor: ParamEditor = () => (
    <Button
      size="sm"
      aria-expanded={open}
      aria-controls={listId}
      aria-label={derive(count, (c) => `Effect order: ${c}`)}
      data-effect-order-toggle=""
      onClick={() => open.set(!open.value)}
    >
      {count}
    </Button>
  );
  return { open, listId, editor };
}

/**
 * The chain's effects in the order they run, each its name and grip (`ReorderGrip`): a drop or an arrow is one move,
 * one undo step. Rows are by place (the n-th row shows the n-th effect), so a moved effect's row is the one at its new
 * place and the grip's focus lands there.
 */
export function EffectOrderList(props: { id: string; model: EffectOrderModel; hidden?: ReadonlyState<boolean> }) {
  const { model } = props;
  const places = derive(model.items, (l) => l.map((_, i) => i));
  return (
    <div
      id={props.id}
      role="list"
      aria-label="Effect order"
      class="msui-block"
      data-effect-order=""
      hidden={props.hidden}
      ref={(el: HTMLElement) => reorderRows(el, '[data-grip]', (id, to) => void model.move(Number(id), to))}
    >
      <For each={places} by={(i) => i}>
        {(index) => {
          const item = derive(model.items, (l) => l[index]);
          const step = (delta: -1 | 1) => {
            const to = index + delta;
            if (to < 0 || to >= model.items.value.length) return false;
            void model.move(index, to);
            return String(to);
          };
          return (
            <ViewRow
              plain
              role="listitem"
              data-id={String(index)}
              label={derive(item, (i) => i?.label ?? '')}
              trailing={<ReorderGrip label={derive(item, (i) => `Move ${i?.label ?? ''}`)} onStep={step} />}
            />
          );
        }}
      </For>
    </div>
  );
}
