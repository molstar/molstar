/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Heading, Note, page, story, ThemePair } from '../../_stories/support.js';
import { Button } from '../../components/button/button.js';
import { installTooltips } from '../../components/tooltip/tooltip.js';
import { Tree } from '../../components/tree/tree.js';
import { type Child, For, onCleanup } from '../../dom/index.js';
import { state } from '../../state.js';
import { ViewSplit } from '../view-split.js';
import { ViewRow } from '../view-frame.js';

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
              <div class="msui-list">
                {['Plane 1', 'Sphere 2'].map((n) => (
                  <ViewRow icon="scissors" label={n} description="Cartoon of Polymer" trailing={actions(n)} />
                ))}
              </div>
              <Heading>A tree (Scene)</Heading>
              <div style="display: flex; flex-direction: column; height: 96px;">
                <Tree
                  rows={state([{ id: 'Polymer' }, { id: 'Ligand' }, { id: 'Water' }])}
                  rowKey={(r) => r.id}
                  level={() => 0}
                  render={(r) => ({
                    icon: 'cartoon',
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
 * divider stays; drag it or use the arrow keys, Home and End; the panel resized keeps the ratio. Light and dark.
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
            const rows = (
              <div class="msui-list" style="overflow: auto; min-height: 0;">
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
                </div>
                {ViewSplit({
                  top: rows,
                  bottom: inspector,
                  size,
                  onResize: (share) => size.set(share),
                  label: 'Resize the inspector',
                })}
              </div>
            );
          }}
        </ThemePair>
      </div>
    )),
};
