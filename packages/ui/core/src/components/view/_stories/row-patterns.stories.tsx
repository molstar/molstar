/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Heading, Note, page, story, ThemePair } from '../../../_stories/support.js';
import { Button } from '../../button/button.js';
import { Pending } from '../../button/pending.js';
import { Icon } from '../../icon/icon.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import { Tree } from '../../tree/tree.js';
import { type Child, For, onCleanup, Show } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { ViewSplit } from '../view-split.js';
import { ViewRow } from '../row.js';

/** The row and part patterns every view shares (styles §8.4, §8.5): where a row's actions show, a view's split. */
const meta: Meta = { title: 'Shell/Row patterns' };
export default meta;

function Panel(props: { children: Child }) {
  return (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      class="msui-surface"
      style="width: 300px; padding: var(--msui-space-1) var(--msui-surface-pad); display: grid; gap: var(--msui-space-2);"
    >
      {props.children}
    </div>
  );
}

const actions = (name: string) => (
  <>
    <Button variant="ghost" size="xs" icon="sliders-horizontal" title={`Options of ${name}`} />
    <Button variant="ghost" size="xs" icon="trash-2" title={`Remove ${name}`} />
  </>
);

/**
 * A list's rows show their trailing actions always (Cuts, Measurements, Snapshots); a dense tree's rows (`Tree`, Scene)
 * on the row's hover, its focus or while picked; an eye or another row state always. Light and dark.
 */
export const RowActions: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>A list shows its rows' actions; a tree shows them on hover.</Note>
        <ThemePair>
          {() => (
            <Panel>
              <Heading>A list (Cuts)</Heading>
              <div>
                {['Plane 1', 'Sphere 2'].map((n) => (
                  <ViewRow icon="scissors" label={n} description="Outline of Body" trailing={actions(n)} />
                ))}
              </div>
              <Heading>A tree (Scene)</Heading>
              <div style="display: flex; flex-direction: column; height: 96px;">
                <Tree
                  rows={state([{ id: 'Body' }, { id: 'Cluster' }, { id: 'Haze' }])}
                  rowKey={(r) => r.id}
                  level={() => 0}
                  render={(r) => ({
                    icon: 'layers',
                    label: r.id,
                    trailing: (
                      <Button variant="ghost" size="xs" icon="ellipsis" title={`More for ${r.id}`} />
                    ) as Child,
                  })}
                  aria-label="Scene"
                />
              </div>
            </Panel>
          )}
        </ThemePair>
      </div>
    )),
};

/**
 * A tree over its inspector on one ratio (`ViewSplit`, styles §8.4): fold or open rows (Add rows, Fewer rows) and the
 * divider stays; drag it or use the arrow keys, Home and End; the panel resized keeps the ratio. Alone: the rows have
 * the room, the inspector is in another place. Light and dark.
 */
export const FixedSplit: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>Adding or removing rows above never moves the divider; each part scrolls inside its share.</Note>
        <ThemePair>
          {() => {
            const count = state(6);
            const size = state<number | undefined>(undefined);
            const alone = state(false);
            const rows = (
              <div style="overflow: auto; min-height: 0;">
                <For each={derive(count, (n) => Array.from({ length: n }, (_, i) => i + 1))} by={(i) => i}>
                  {(i) => <ViewRow icon="box" label={`Row ${i}`} />}
                </For>
              </div>
            ) as HTMLElement;
            const inspector = (
              <div style="overflow: auto; min-height: 0;">
                <Heading>Inspector</Heading>
                <Note>The picked row's details.</Note>
              </div>
            ) as HTMLElement;
            return (
              <div class="msui-surface" style="width: 300px; height: 360px; display: flex; flex-direction: column;">
                <div style="display: flex; gap: var(--msui-space-1); padding: var(--msui-space-1);">
                  <Button size="sm" onClick={() => count.set(count.value + 6)}>
                    Add rows
                  </Button>
                  <Button size="sm" onClick={() => count.set(Math.max(1, count.value - 6))}>
                    Fewer rows
                  </Button>
                  <Button size="sm" pressed={alone} onClick={() => alone.set(!alone.value)}>
                    Alone
                  </Button>
                </div>
                {ViewSplit({
                  top: rows,
                  bottom: inspector,
                  size,
                  onResize: (share) => size.set(share),
                  label: 'Resize the inspector',
                  alone,
                })}
              </div>
            );
          }}
        </ThemePair>
      </div>
    )),
};

/**
 * A row's async state (styles §8.5, `Pending`): press an eye; for two seconds its work runs, a spinner in its place,
 * the eye disabled, the row `aria-busy`; a list row and a tree row the same. Light and dark.
 */
export const RowBusy: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>Press an eye: the row is busy until its work settles (two seconds here).</Note>
        <ThemePair>
          {() => {
            const pending = new Pending<string>();
            const shown = new Map(['Field', 'Body', 'Cluster'].map((k) => [k, state(true)]));
            const eye = (key: string) => (
              <Button
                variant="ghost"
                size="xs"
                icon={
                  <Show when={shown.get(key)!} fallback={() => <Icon name="eye-off" />}>
                    {() => <Icon name="eye" />}
                  </Show>
                }
                title={`Visibility of ${key}`}
                pressed={shown.get(key)!}
                data-eye=""
                busy={pending.busy(key)}
                rowState={derive(shown.get(key)!, (v) => !v)}
                onClick={() =>
                  void pending
                    .run(key, () => new Promise<void>((go) => setTimeout(go, 2000)))
                    .then(() => shown.get(key)!.set(!shown.get(key)!.value))
                }
              />
            );
            return (
              <Panel>
                <Heading>A list</Heading>
                <div>
                  <ViewRow
                    icon="cloud"
                    label="Field"
                    trailing={eye('Field')}
                    aria-busy={derive(pending.busy('Field'), (b) => (b ? 'true' : undefined))}
                  />
                </div>
                <Heading>A tree</Heading>
                <div style="display: flex; flex-direction: column; height: 64px;">
                  <Tree
                    rows={state([{ id: 'Body' }, { id: 'Cluster' }])}
                    rowKey={(r) => r.id}
                    level={() => 0}
                    render={(r) => ({ icon: 'layers', label: r.id, trailing: eye(r.id), working: pending.busy(r.id) })}
                    aria-label="Scene"
                  />
                </div>
              </Panel>
            );
          }}
        </ThemePair>
      </div>
    )),
};
