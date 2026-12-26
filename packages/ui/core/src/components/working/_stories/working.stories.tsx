/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Heading, Note, page, story, ThemePair } from '../../../_stories/support.js';
import { CommandManager } from '../../../commands/manager.js';
import type { Child } from '../../../dom/index.js';
import { pagePainted } from '../../../dom/painted.js';
import { state } from '../../../state.js';
import type { Action } from '../../action/action.js';
import { ActionFooter } from '../../action-footer/action-footer.js';
import { ActionToolbar, Button } from '../../button/button.js';
import { Pending } from '../../button/pending.js';
import { openMenu } from '../../context-menu/context-menu.js';
import { Segmented } from '../../segmented/segmented.js';
import { Switch } from '../../switch/switch.js';
import { Toolbar } from '../../toolbar/toolbar.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import { ViewRow } from '../../view/row.js';
import { SwitchRow } from '../../view/switch-row.js';

const meta: Meta = { title: 'Components/Working' };
export default meta;

const Delays = ['50', '300', '3000'] as const;
type Ends = 'done' | 'failed' | 'told';

const wait = (ms: number, signal?: AbortSignal) =>
  new Promise<void>((go, no) => {
    const t = setTimeout(go, ms);
    signal?.addEventListener('abort', () => {
      clearTimeout(t);
      no(new Error('Stopped'));
    });
  });

/**
 * Every part that takes an action, on one command, an own action with a promise, and a value on its way (action §5):
 * how long the work takes and how it ends are picked above. Each answers in the next frame; a spinner after 150 ms; a
 * switch and an eye stand at what was asked, and turn back pressed again.
 */
export const EveryPart: StoryObj = {
  render: () =>
    story(() => {
      const ms = state<string>('3000');
      const ends = state<Ends>('done');
      const last = state('');
      const work = async (signal?: AbortSignal, told?: (share: number) => void) => {
        const total = Number(ms.value);
        for (let i = 0; i < 10; i++) {
          if (ends.value === 'told') told?.(i / 10);
          await wait(total / 10, signal);
        }
        if (ends.value === 'failed') throw new Error('No connection to the server.');
      };
      const visible = new State(true);
      const manager = new CommandManager<object>({ context: new State<object>({}), painted: pagePainted });
      manager.register([
        {
          id: 'render',
          title: 'Render',
          category: 'Demo',
          icon: 'camera',
          run: async (_args, _ctx, signal, o) => {
            await work(signal, (share) => o?.onProgress?.({ current: share, max: 1 }));
            return {};
          },
        },
        {
          id: 'show',
          title: 'Show',
          category: 'Demo',
          run: async (args, _ctx, signal, o) => {
            await work(signal, (share) => o?.onProgress?.({ current: share, max: 1 }));
            visible.set((args as { on: boolean }).on);
            return {};
          },
        },
      ]);
      manager.outcomes.subscribe((o) => last.set(`${o.kind}${'message' in o && o.message ? `: ${o.message}` : ''}`));
      const command: Action = { command: 'render' };
      const promise = new Pending().action('save', {
        label: 'Save',
        icon: 'download',
        run: () => work().catch((e) => last.set(`Save: ${e.message}`)),
      });
      const eye = manager.transactions.action(
        { label: 'Visibility of Beta', icon: 'eye' },
        { key: 'beta/visible', read: visible, send: (on, o) => manager.run('show', { on }, o) },
      );
      const removed = state(false);
      const column = (title: string, a: Action): Child => (
        <div style="display: grid; gap: var(--msui-space-2); justify-items: start;">
          <Note>{title}</Note>
          <Button action={a} source={manager} />
          <Button action={a} source={manager} labelled />
          <Button action={a} source={manager} icon={undefined}>
            Words alone
          </Button>
          <Button action={a} source={manager} variant="primary" icon={undefined}>
            Words alone, first
          </Button>
          <ActionToolbar label="Actions" source={manager} actions={[{ id: 'a', labelled: true, ...a }]} />
          <Toolbar source={manager} groups={[{ id: 'g', label: 'Tools', items: [{ id: 'a', ...a }] }]} />
          <Button
            onClick={(e: MouseEvent) =>
              openMenu(
                { below: e.currentTarget as Element },
                [
                  { id: 'a', ...a },
                  { id: 'b', label: 'Another', run: () => {} },
                ],
                { source: manager },
              )
            }
          >
            Menu…
          </Button>
          <div class="msui-surface" style="width: 260px;">
            <ActionFooter action={a} secondary={a} source={manager} />
          </div>
        </div>
      );
      return (
        <div style={page} ref={(el: HTMLElement) => void installTooltips(el)}>
          <Heading>Every part, at work</Heading>
          <div style="display: flex; gap: var(--msui-space-3); align-items: center;">
            <Segmented
              value={ms}
              onChange={(v) => ms.set(v)}
              options={Delays.map((d) => ({ value: d, label: `${d} ms` }))}
              aria-label="How long"
            />
            <Segmented
              value={ends}
              onChange={(v) => ends.set(v as Ends)}
              options={[
                { value: 'done', label: 'Done' },
                { value: 'told', label: 'Done, telling how far' },
                { value: 'failed', label: 'Fails' },
              ]}
              aria-label="How it ends"
            />
            <Button onClick={() => void manager.cancel()}>Cancel</Button>
            <span>{last}</span>
          </div>
          <ThemePair>
            {() => (
              <>
                <div style="display: flex; gap: var(--msui-space-4);">
                  {column('A command', command)}
                  {column('A promise', promise)}
                </div>
                <Note>A value on its way: a switch, a row's, an eye</Note>
                <div class="msui-surface" style="width: 320px;">
                  <SwitchRow label="Beta" description="A switch in a row" action={eye} />
                  <ViewRow
                    icon="layers"
                    label="Beta"
                    removed={removed}
                    trailing={
                      <>
                        <Button action={eye} variant="ghost" size="xs" data-eye="" />
                        <Button
                          variant="ghost"
                          size="xs"
                          icon="trash-2"
                          title="Remove (comes back)"
                          onClick={() => {
                            removed.set(true);
                            void wait(Number(ms.value)).then(() => removed.set(false));
                          }}
                        />
                      </>
                    }
                  />
                </div>
                <Switch action={eye} />
              </>
            )}
          </ThemePair>
        </div>
      );
    }),
};
