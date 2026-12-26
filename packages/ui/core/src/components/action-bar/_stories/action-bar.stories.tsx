/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Heading, Note, page, story, ThemePair } from '../../../_stories/support.js';
import { Transactions } from '../../../commands/transactions.js';
import { ActionFooter } from '../../action-footer/action-footer.js';
import { Button } from '../../button/button.js';
import type { MenuItem } from '../../context-menu/menu-level.js';
import { ColorButton } from '../../swatches/color-button.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import { ViewEmpty, ViewError } from '../../view/blocks.js';
import { ViewRow } from '../../view/row.js';
import { ActionBar } from '../action-bar.js';

const meta: Meta = { title: 'Components/Actions in a row' };
export default meta;

const run = () => {};
const actions: readonly MenuItem[] = [
  { id: 'add', label: 'Add', icon: 'plus', items: ['Cartoon', 'Surface'].map((label) => ({ id: label, label, run })) },
  { id: 'focus', label: 'Focus', icon: 'focus', run },
  { id: 'select', label: 'Select', icon: 'mouse-pointer-click', run },
  { id: 'move', label: 'Move…', icon: 'rotate-3d', run },
];
const more = (): readonly MenuItem[] => [
  { id: 'remove', label: 'Remove', icon: 'trash-2', danger: true, separated: true, run },
];

/** `ActionBar` (styles §8.5) as its room goes: the words first, then the last actions, into "…". Drag the last one's corner. */
export const Bar: StoryObj = {
  render: () =>
    story(() => (
      <div style={page} ref={(el: HTMLElement) => void installTooltips(el)}>
        {[320, 180, 100, 60].map((w) => (
          <div class="msui-surface" style={`width: ${w}px;`}>
            <ActionBar label="Actions on Chain A" actions={actions} more={more} />
          </div>
        ))}
        <div class="msui-surface" style="width: 300px; overflow: hidden; resize: horizontal;">
          <ActionBar label="Actions on Chain A" actions={actions} more={more} />
        </div>
      </div>
    )),
};

/** `ColorButton` in rows: a pick shows at once, one step; the second row's edit fails, and goes back. */
export const Colors: StoryObj = {
  render: () =>
    story(() => {
      const transactions = new Transactions({ endGesture: () => {} });
      const row = (name: string, ok: boolean) => {
        const color = new State(ok ? 0x3362b2 : 0xe5484d);
        const field = transactions.field({
          key: name,
          read: color,
          send: async (v) => {
            await new Promise((r) => setTimeout(r, 1000));
            if (!ok) return { ok, message: 'The map is locked.' };
            color.set(v);
            return { ok };
          },
        });
        return <ViewRow icon="box" label={name} trailing={<ColorButton label={`Color of ${name}`} {...field} />} />;
      };
      return (
        <div style={page} ref={(el: HTMLElement) => void installTooltips(el)}>
          <div class="msui-surface" style="width: 300px;">
            {row('2Fo-Fc', true)}
            {row('Fo-Fc, refused', false)}
          </div>
        </div>
      );
    }),
};

/** Words that can be pressed look it at rest (styles §8.5); an icon alone by its place. In light, dark and high contrast. */
export const Words: StoryObj = {
  render: () =>
    story(() => {
      const content = () => (
        <div class="msui-surface" style="width: 320px;">
          <ViewRow
            plain
            label="Lens"
            description="a row says what is"
            trailing={
              <>
                <Button variant="ghost" size="xs">
                  2×
                </Button>
                <Button variant="ghost" size="xs" icon="eye" title="Show" />
              </>
            }
          />
          <div class="msui-block" style="display: flex; gap: var(--msui-space-1); align-items: center;">
            <Button variant="ghost" size="sm">
              Ghost
            </Button>
            <Button variant="ghost" size="sm" icon="plus">
              With an icon
            </Button>
            <Button size="sm">Default</Button>
            <Button size="sm" variant="primary">
              Primary
            </Button>
            <Button variant="ghost" size="sm" icon="ellipsis" title="More" />
          </div>
          <div class="msui-block" style="display: flex; gap: var(--msui-space-1); align-items: center;">
            <Button variant="ghost" size="sm" reason="Nothing to clear">
              Cannot run
            </Button>
            <Button variant="ghost" size="sm" pressed>
              On
            </Button>
          </div>
          <ViewEmpty
            action={
              <>
                <Button variant="ghost">Open a file…</Button>
                <Button>Load an example</Button>
              </>
            }
          >
            Nothing is loaded.
          </ViewEmpty>
          <ViewError action={<Button variant="ghost">Retry</Button>}>No connection to the server.</ViewError>
          <ActionFooter
            onReset={run}
            info="1.2 MB"
            action={{ label: 'Download', run }}
            secondary={{ label: 'Copy', run }}
          />
        </div>
      );
      return (
        <div style={page} ref={(el: HTMLElement) => void installTooltips(el)}>
          <Heading>Words at rest</Heading>
          <ThemePair>{content}</ThemePair>
          <div
            data-msui-theme="contrast"
            style="padding: var(--msui-space-3); background: var(--msui-bg); color: var(--msui-text); width: max-content;"
          >
            <Note>High contrast</Note>
            {content()}
          </div>
        </div>
      );
    }),
};
