/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Note, page, story } from '../../_stories/support.js';
import { Button } from '../../components/button/button.js';
import { domView } from '../../dom/index.js';
import { keepLayout } from '../keep.js';
import { SectionList } from '../section-list.js';
import type { ShellModel, ShellViewContext, ShellViewDef } from '../shell-model.js';
import { lazyView } from '../view-frame.js';
import { ViewStack } from '../../components/view/blocks.js';
import { type DemoOptions, DemoShell } from './demo.js';

/**
 * Keeping the layout and its contributions (shell §2): the keeper, a window's kept place, a conditional view giving
 * way, a lazy view, sections that count.
 */
const meta: Meta = { title: 'Shell/Keeper', excludeStories: ['KeeperDemo'], parameters: { layout: 'fullscreen' } };
export default meta;

const view = (id: string, extra: Partial<ShellViewDef> = {}): ShellViewDef => ({
  id,
  title: id[0].toUpperCase() + id.slice(1),
  icon: 'file',
  render: domView<ShellViewContext>(() => <ViewStack>{id}</ViewStack>),
  ...extra,
});

const shellStory = (options: DemoOptions, note: string, controls?: () => Node): StoryObj => ({
  render: () =>
    story(() => (
      <div style="display: grid; grid-template-rows: auto 1fr; height: 100vh;">
        <div style={page}>
          <Note>{note}</Note>
          {controls?.()}
        </div>
        <DemoShell options={{ height: '100%', ...options }} />
      </div>
    )),
});

/** A lazy view whose first load fails: one line with Retry; the second load succeeds. */
export const LazyView = (() => {
  let attempts = 0;
  const lazy = lazyView(
    async () => {
      if (attempts++ === 0) throw new Error('offline');
      return domView<ShellViewContext>(() => <ViewStack>Loaded.</ViewStack>);
    },
    { what: 'The plot' },
  );
  return shellStory(
    { setup: (s: ShellModel) => (s.registerViews([view('plot', { render: lazy })]), s.show('plot')) },
    'The Plot view loads on its first show. The first load fails: press Retry.',
  );
})();

/** A conditional view gives way: while Live shows it is the open view; hiding it brings the one shown before it back. */
export const GivesWay = (() => {
  const live = new State(true);
  return shellStory(
    {
      setup: (s: ShellModel) => {
        s.registerViews([view('live', { visible: live })]);
        s.show('inspect');
        s.show('live');
      },
    },
    'Live is shown after Inspect. Toggle it: the group shows Inspect again, and stays folded if it was folded.',
    () => (
      <div>
        <Button onClick={() => live.set(!live.value)}>Toggle Live</Button>
      </div>
    ),
  );
})();

/** Sections that count: the one empty line shows while every section says 0 rows. */
export const SectionsThatCount = (() => {
  const a = new State(0);
  const b = new State(0);
  const section = (id: string, count: State<number>) => ({
    id,
    slot: 'rows',
    title: id,
    count,
    render: domView<ShellViewContext>(() => <p>{id} rows</p>),
  });
  return shellStory(
    {
      setup: (s: ShellModel) => {
        s.registerSections([section('first', a), section('second', b)]);
        s.registerViews([
          view('rows', {
            render: domView<ShellViewContext>((p) => (
              <SectionList shell={p.ctx.shell} slot="rows" ctx={p.ctx} empty="Nothing to show." />
            )),
          }),
        ]);
        s.show('rows');
      },
    },
    'Raise a count: its section shows. Both at 0: one empty line.',
    () => (
      <div style="display: flex; gap: var(--msui-space-2);">
        <Button onClick={() => a.set(a.value ? 0 : 3)}>First: rows or none</Button>
        <Button onClick={() => b.set(b.value ? 0 : 2)}>Second: rows or none</Button>
      </div>
    ),
  );
})();

/** The keeper on a store (here a list): what it wrote, said above the shell. */
export function KeeperDemo(props: { setup?: (s: ShellModel) => void }) {
  const writes = new State<readonly number[]>([]);
  return (
    <div style="display: grid; grid-template-rows: auto 1fr; height: 100vh;">
      <div style={page}>
        <Note>
          The keeper writes the layout 150 ms after the last change. Writes so far (characters):{' '}
          <span data-writes="">{derive(writes, (w) => w.join(', ') || 'none')}</span>.
        </Note>
      </div>
      <DemoShell
        options={{
          height: '100%',
          setup: (s) => {
            keepLayout(s, {
              read: () => undefined,
              write: (v) => writes.set([...writes.value, JSON.stringify(v).length]),
            });
            props.setup?.(s);
          },
        }}
      />
    </div>
  );
}

/** The keeper: float a view, drag it; the store gets one write after you stop. */
export const Keeper: StoryObj = { render: () => story(() => <KeeperDemo />) };
