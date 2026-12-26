/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Layouts persons keep: how each is arranged, and how a kept one is opened at three widths and saved again. Both are
// used by the test and were used to record `kept-layouts.json` from the sources before holds, so a kept layout is
// compared with what it opened as then, not with what the code of today makes of it. Where each view was left was stored
// beside the shell's layout (`panes`, `bands`) and is in it now (`places`): `asNow` says the recorded values so.

import { State } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import { domView } from '@molstar/ui/dom';
import { findView } from '@molstar/ui/shell/layout';
import type { ShellModel } from '@molstar/ui/shell/shell-model';
import { DefaultStructViewerSpec, type StagePanePart } from '../index.js';
import { microtasks, mountViewer } from './fixture.js';

const P = { by: 'person' } as const;
const Pane = 'ext.pane.pae';
type Run = (id: string, args?: object) => Promise<unknown>;

/** A layout kept (the `layout` store's value) and what it opens as: wide, narrow, in compact, wide again, then saved. */
export interface KeptLayout {
  readonly kept: unknown;
  readonly opened: Readonly<Record<string, unknown>>;
  readonly saved: unknown;
}

const wide = (s: ShellModel) => (s.setWidth(1440), s.setArea(1060, 860));
const narrow = (s: ShellModel) => (s.setWidth(800), s.setArea(420, 600));

/** The arrangements, each a person's (or a host's) acts on a viewer 1440 px wide. */
export const Arrangements: Readonly<Record<string, (s: ShellModel, run: Run) => Promise<void> | void>> = {
  'a tab hidden, the panel wider': (s) => {
    s.show('core.tab.home');
    s.close('core.tab.snapshots');
    s.resize('right', 420, P);
  },
  'columns at both sides and a group at the bottom, sized': (s) => {
    s.move('core.tab.scene', { kind: 'edge', home: 'left', size: 300 });
    s.move('core.tab.history', { kind: 'edge', home: 'bottom', size: 210 });
    s.move('core.tab.settings', { kind: 'split', node: 'right', side: 'bottom', size: 260 });
  },
  'the panel folded, the views at the left': (s) => {
    s.move('core.tab.scene', { kind: 'edge', home: 'left' });
    s.show('core.tab.home');
    s.fold('right', P);
  },
  'the rail hidden': (s) => s.toggleRail(false, P),
  'a pane floating, a view in a window, the band sized': async (s, run) => {
    await run('view.open', { view: 'pae' });
    await run('view.pop-out', { pane: 'pae' });
    const id = findView(s.layout.value, Pane)!.group.id;
    s.setWindowRect(id, { x: 90, y: 110, width: 420, height: 380 }, P);
    s.float('core.tab.history', { x: 30, y: 40, width: 10, height: 10 });
    s.bands.setSize('core.top.sequence', 150, P);
  },
  'three columns, saved while narrow': (s) => {
    s.move('core.tab.scene', { kind: 'edge', home: 'left', size: 320 });
    s.move('core.tab.history', { kind: 'split', node: 'main', side: 'right', size: 260 });
    s.show('core.tab.scene');
    s.show('core.tab.home');
    narrow(s);
  },
};

const pane: StagePanePart = {
  place: 'stage-pane',
  id: Pane,
  label: 'PAE',
  icon: 'layout-grid',
  when: () => new State(true),
  view: domView(() => document.createElement('div')),
};
const timers = { setTimeout: () => 0, clearTimeout: () => {} };

async function mount(plugin: StructPlugin) {
  const d = DefaultStructViewerSpec();
  const m = await mountViewer(plugin, { ...d, places: [...d.places, pane] }, { timers });
  wide(m.viewer.shell);
  await microtasks();
  return m;
}

const run =
  (plugin: StructPlugin): Run =>
  (id, args = {}) =>
    (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<unknown> }).run(id, args, {
      origin: 'person',
    });
const plain = (v: unknown) => JSON.parse(JSON.stringify(v));
/** A recorded value without the State tree's and Animation's tabs, which are Scene's now (no recorded one shows them). */
const withoutRetiredTabs = <T>(v: T): T =>
  JSON.parse(JSON.stringify(v), (_, x) =>
    Array.isArray(x) ? x.filter((i) => i !== 'core.tab.state-tree' && i !== 'core.tab.animation') : x,
  );
const kept = (plugin: StructPlugin) => {
  const { shell, panes, bands } = plugin.models.settings.group('layout').value as Record<string, unknown>;
  return plain({ shell, panes, bands });
};

type Places = Record<string, object>;

/**
 * A recorded store value as it is stored now: a window's rectangle, a pane's place, a band's size and where it lay (the
 * sequence's, open in each) in `places`.
 */
export function asNow(value: unknown): unknown {
  const { shell, panes, bands } = value as { shell: { places?: Places }; panes?: Places; bands?: Places };
  const { places: rects = {}, ...rest } = shell;
  const places = {
    ...Object.fromEntries(Object.entries(rects).map(([id, rect]) => [id, { floating: true, rect }])),
    ...panes,
    'core.top.sequence': { edge: 'top', at: 0, ...(bands && { size: bands['core.top.sequence'] }) },
  };
  return withoutRetiredTabs({ shell: { ...rest, places } });
}

/** An opened layout without where its views were left: what shows. */
export function shown(opened: Readonly<Record<string, unknown>>): unknown {
  return Object.fromEntries(
    Object.entries(opened).map(([at, l]) => {
      const { places: _, ...rest } = l as { places?: unknown };
      return [at, withoutRetiredTabs(rest)];
    }),
  );
}

/** What an arrangement keeps in the store. */
export async function keep(plugin: StructPlugin, name: string): Promise<unknown> {
  await run(plugin)('storage.clear', { confirm: true });
  const m = await mount(plugin);
  // as the viewer opened over a structure when these were recorded: Home, folded
  m.viewer.shell.show('core.tab.home');
  m.viewer.shell.rest('right');
  await Arrangements[name](m.viewer.shell, run(plugin));
  await m.close();
  await plugin.settle();
  return kept(plugin);
}

/** A kept layout opened in a new viewer: what it is at each width, and what is kept again. */
export async function open(plugin: StructPlugin, value: unknown): Promise<Omit<KeptLayout, 'kept'>> {
  await run(plugin)('storage.clear', { confirm: true });
  await run(plugin)('settings.set', { area: 'layout', values: value as object });
  const m = await mount(plugin);
  const s = m.viewer.shell;
  const opened: Record<string, unknown> = { wide: plain(s.layout.value) };
  narrow(s);
  opened.narrow = plain(s.layout.value);
  s.setWidth(600);
  s.setArea(600, 700);
  opened.compact = plain(s.layout.value);
  wide(s);
  opened['wide again'] = plain(s.layout.value);
  s.toggleRail();
  s.toggleRail();
  await m.close();
  await plugin.settle();
  return { opened, saved: kept(plugin) };
}
