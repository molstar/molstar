/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// How a page's reader selects with no viewer around the Selection panel (viewer › Selection › In a page): what a click on
// the canvas does and its level, and the text of a selection. The viewer has them in its toolbar and its command menu.

import { derive, State } from '@molstar/core/reactive';
import type { StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { TxSpec } from '@molstar/ui/commands/transactions';
import { ActionToolbar, Button } from '@molstar/ui/components/button/button';
import { openMenu } from '@molstar/ui/components/context-menu/context-menu';
import { Icon } from '@molstar/ui/components/icon/icon';
import { SegmentedStrip } from '@molstar/ui/components/segmented/strip';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { ViewError, ViewStack, ViewToolbar } from '@molstar/ui/components/view/blocks';
import { type Child, domView, onCleanup, Show } from '@molstar/ui/dom';
import type { PanelContext, PanelHost } from '../../panels/panel.js';
import { examplesOf } from '@molstar/struct-plugin/selection/examples';
import { levelIcon, levelMenu, levelWord } from './level-menu.js';

/** Interact or Select, and what a click picks; nothing where there is no canvas to click. */
export function ClickMode(props: { host: PanelHost }): Child {
  const { plugin, run } = props.host;
  const { mode } = plugin.models.selection;
  const { transactions } = plugin.commands;
  const edit: TxSpec<'interact' | 'select'> = {
    key: 'selection/mode',
    read: mode,
    send: (to, options) => run('selection.set-mode', { mode: to }, options),
  };
  const levels = (
    <Button
      variant="ghost"
      size="sm"
      icon={<Show when={levelIcon(plugin)}>{(icon) => <Icon name={icon} />}</Show>}
      title="What a click picks"
      aria-haspopup="menu"
      onClick={(e) =>
        openMenu({ below: e.currentTarget as HTMLElement }, [...levelMenu(plugin).value], { source: plugin.commands })
      }
    >
      {levelWord(plugin)}
    </Button>
  );
  return (
    <Show when={derive(plugin.canvas, (c) => c.status !== 'none')}>
      {() => (
        <ViewToolbar label="What a click does">
          <SegmentedStrip
            size="sm"
            aria-label="A click on the structure"
            options={[
              { value: 'interact', label: 'Interact' },
              { value: 'select', label: 'Select' },
            ]}
            value={transactions.field(edit).value}
            onChange={(to: 'interact' | 'select') => void transactions.edit(edit, to)}
          />
          <Show when={derive(mode, (m) => m === 'select')}>{() => levels}</Show>
        </ViewToolbar>
      )}
    </Show>
  );
}

const AnswerPlace = {
  height: 'calc(var(--panel-answer-lines, 2) * var(--msui-leading-sm))',
  overflow: 'auto',
} as const;

type Op = 'set' | 'add' | 'remove';
const Ops: readonly (readonly [Op, string, string])[] = [
  // not "Select": beside it that is what a click does
  ['set', 'Go', 'Select only this (Enter)'],
  ['add', 'Add', 'Add this to the selection'],
  ['remove', 'Subtract', 'Take this out of the selection'],
];

/**
 * The field a selection is typed in, in every language the plugin reads (plugin › Targets): what it does not read, or
 * finds nothing for, is said under it, the text kept; how much it selected there too, until the selection is another.
 * The status line says neither. The answer's place is kept, two lines that scroll: nothing under it moves.
 */
export function SelectionField(props: { host: PanelHost }): Child {
  const { plugin, shared } = props.host;
  const text = shared.of('selection.text', () => new State(''));
  const said = new State<{ readonly ok: boolean; readonly message: string } | undefined>(undefined);
  const empty = derive(text, (t) => (t.trim() ? undefined : 'Type what to select first'));
  const { summary } = plugin.models.selection;
  let running = 0;
  const changed = summary.listen(() => {
    if (!running) said.set(undefined);
  });
  onCleanup(changed);
  const select = async (op: Op) => {
    const target = text.value.trim();
    if (!target) return;
    running++;
    const r = await run(plugin, target, op).finally(() => running--);
    // typed on meanwhile: the answer is to another text
    if (text.value.trim() === target) said.set({ ok: r.ok, message: r.message ?? '' });
  };
  return (
    <div data-selection-field="">
      <ViewStack>
        <TextInput
          value={text}
          placeholder={derive(plugin.models.scene.roots, () => examplesOf(plugin).join(', or ') || 'A:10-20')}
          aria-label="Select by text"
          onInput={(v) => {
            text.set(v);
            said.set(undefined);
          }}
          onSubmit={() => void select('set')}
        />
        <ActionToolbar
          label="Select what is typed"
          actions={Ops.map(([op, label, tip]) => ({
            id: op,
            label,
            icon: op === 'set' ? 'mouse-pointer-click' : op === 'add' ? 'plus' : 'minus',
            labelled: true,
            tip,
            reason: empty,
            run: () => void select(op),
          }))}
        />
        <div data-selection-answer="" style={AnswerPlace}>
          <Show when={derive(said, (s) => (s?.message ? s : undefined))}>
            {(s) =>
              s.ok ? (
                <p class="msui-muted msui-block" role="status">
                  {s.message}
                </p>
              ) : (
                <ViewError>{s.message}</ViewError>
              )
            }
          </Show>
        </div>
      </ViewStack>
    </div>
  );
}

/** Quiet: its answer is under the field, not in the line too. */
const run = (plugin: StructPlugin, target: string, op: Op) =>
  (
    plugin.commands as unknown as {
      run(id: string, args: object, o: object): Promise<StructResult & { message?: string }>;
    }
  ).run('selection.set', { target, op }, { origin: 'person', quiet: true });

export const ModeView = domView<PanelContext>(({ ctx }) => <ClickMode host={ctx.viewer} />);
export const TextView = domView<PanelContext>(({ ctx }) => <SelectionField host={ctx.viewer} />);

/** Both at the panel's top, each until the page has it in an element of its own. */
export function Picking(props: { host: PanelHost; apart: NonNullable<PanelHost['apart']> }): Child {
  const { host, apart } = props;
  const here = (id: string) => derive(apart(id), (is) => !is);
  return (
    <ViewStack>
      <Show when={here('core.selection.mode')}>{() => <ClickMode host={host} />}</Show>
      <Show when={here('core.selection.field')}>{() => <SelectionField host={host} />}</Show>
    </ViewStack>
  );
}
