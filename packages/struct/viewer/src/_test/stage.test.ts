// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { until } from '@molstar/test-harness/wait';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { State, Subject } from '@molstar/core/reactive';
import { domView, flush } from '@molstar/ui/dom';
import { findView, viewOpen } from '@molstar/ui/shell/layout';
import { StageModel } from '@molstar/ui/stage/stage-model';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructViewerSpec, type StructViewerSpec } from '../index.js';
import { bindStage, statusBridge } from '../testing.js';
import { bandLensShows } from '../views/sequence/sequence-band.js';
import { DefaultStagePaneBox } from '../spec.js';
import { loadPaneChrome } from '../panes.js';
import { loadHistoryPanels } from '../views/history/history-tab.js';
import {
  defaultPlugin,
  holdStyles,
  ligandsCif,
  load1cbs,
  manualTimers,
  microtasks,
  mountViewer,
  labelsOf,
  nowOf,
} from './fixture.js';

// The stage and its chrome (viewer › Stage): a test per row, F-SHELL-11…17.

holdStyles();

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
  // `runTask`'s work chunk loads on first use (a dynamic import, real time): the tests that wait a few microtasks for
  // a host task's work to start need it loaded, whichever test a shuffled order runs first
  await plugin.runTask('Warm up', async () => 0);
  // the stage panes' chrome is a chunk (viewer › Layout › Stage panes): loaded ahead, so a pane draws at its open
  await loadPaneChrome();
});
afterAll(async () => {
  await plugin?.dispose();
});
let close: (() => Promise<void>) | undefined;
afterEach(async () => {
  await close?.();
  close = undefined;
  vi.useRealTimers();
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.commands.run('storage.clear', { confirm: true });
  await plugin.settle();
});

const run = (id: string, args: object = {}) =>
  (plugin.commands as unknown as { run(id: string, a: object): Promise<{ ok: boolean }> }).run(id, args);

/** What `bindStage` reads of a plugin. */
const fakePlugin = (current: State<any>) =>
  ({
    models: {
      scene: { roots: new State([]) },
      tasks: { busy: new State(false) },
      canvas: {
        look: () => new State({ background: { color: 0xffffff } }),
        shownBackground: () => new State(undefined),
      },
      hover: { current },
    },
  }) as unknown as StructPlugin;

describe('the stage and its chrome', () => {
  it("F-SHELL-11: the status column: a result with Undo, an undo with Redo, a failure with Retry and Show, a task's Cancel", async () => {
    const timers = manualTimers();
    const m = await mountViewer(plugin, undefined, { timers });
    close = m.close;
    const status = m.viewer.status;
    await load1cbs(plugin);
    expect(status.current.value?.kind).toBe('success');
    expect(labelsOf(plugin, status.current.value?.actions)).toEqual(['Undo']);
    nowOf(plugin, status.current.value!.actions![0]).run!();
    await plugin.settle();
    await microtasks();
    expect(labelsOf(plugin, status.current.value?.actions)).toEqual(['Redo']);
    await run('data.load-url', { url: 'fixture:missing.cif' });
    expect(status.current.value?.kind).toBe('error');
    expect(labelsOf(plugin, status.current.value?.actions)).toEqual(['Retry', 'Show']);
    // a failed navigation shows too (every failure lands here); a successful one says nothing
    await run('view.open', { view: 'nope' });
    expect(status.current.value).toMatchObject({ kind: 'error' });
    expect(status.current.value?.text).toContain('nope');
    await run('view.open', { view: 'scene' });
    expect(status.current.value).toMatchObject({ kind: 'error' });
    await run('data.load-url', { url: 'fixture:missing.cif' });
    // the failure is the runner's log entry, once (the status line does not write it again)
    plugin.models.log.flush();
    const failures = plugin.models.log.entries.value.filter((e) => e.code === 'struct.data.load-failed');
    expect(failures.map((e) => [e.kind, e.source])).toEqual([
      ['error', 'data'],
      ['error', 'data'],
    ]);
    // Show opens History, the Log under its steps at its problems
    nowOf(plugin, status.current.value!.actions![1]).run!();
    await microtasks();
    expect(m.viewer.shell.card.value).toBeUndefined();
    expect(findView(m.viewer.shell.layout.value, 'core.tab.history')?.group.active).toBe('core.tab.history');
    expect(plugin.models.log.filter.value).toEqual({ kinds: ['warning', 'error'] });
    plugin.models.log.setFilter({});
    // a task past the wait, with Cancel aborting its signal
    let aborted = false;
    const work = plugin.runTask('Long work', ({ signal }) => {
      // its work starts once its chunk is loaded: aborted before, it ends at once
      const end = (resolve: () => void) => {
        aborted = true;
        resolve();
      };
      return new Promise<void>((resolve) =>
        signal.aborted ? end(resolve) : signal.addEventListener('abort', () => end(resolve)),
      );
    });
    await microtasks();
    expect(status.tasks.value).toHaveLength(0);
    timers.runAll();
    expect(status.tasks.value.map((t) => t.label)).toEqual(['Long work']);
    expect(status.tasks.value[0].abort).toBeDefined();
    status.tasks.value[0].abort?.();
    const outcome = await work.then(
      () => 'done',
      () => 'aborted',
    );
    // aborted before its work started, or its work saw the signal
    expect(aborted || outcome === 'aborted').toBe(true);
    await microtasks();
    expect(plugin.models.tasks.list.value).toHaveLength(0);
    expect(status.tasks.value).toHaveLength(0);
  });

  it('a gesture’s runs say one line: a drag’s sends with the same words are one status line and one log entry', async () => {
    const m = await mountViewer(plugin, undefined, { timers: manualTimers() });
    close = m.close;
    await load1cbs(plugin);
    const scene = plugin.models.scene;
    const repr = [...scene.roots.value]
      .flatMap((r) => scene.children(r.id, 'components').value)
      .flatMap((c) => scene.children(c.id).value)
      .find((n) => n.kind === 'representation')!;
    const send = (value: number) =>
      (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<unknown> }).run(
        'representation.update',
        { ref: repr.id, path: 'type.params.alpha', value },
        { origin: 'person', gesture: 'drag:1' },
      );
    await send(0.5);
    await send(0.4);
    plugin.commands.endGesture?.('drag:1');
    plugin.models.log.flush();
    const lines = plugin.models.log.entries.value.filter((e) => /Opacity changed/.test(e.text));
    expect(lines).toHaveLength(1);
    // Hide says what it did, once: its layer runs inside it are not lines of their own
    await run('selection.set', { target: 'A:10-20' });
    await run('representation.hide', { target: 'selection' });
    plugin.models.log.flush();
    const texts = plugin.models.log.entries.value.map((e) => e.text);
    expect(texts.filter((t) => /^Hidden: /.test(t))).toHaveLength(1);
    expect(texts.filter((t) => /^Added transparency/.test(t))).toEqual([]);
    await run('selection.clear');
  });

  it('F-LOG-3: a task with parts: the status line shows its parts and Cancel, History lists them; cancelled at a part, then at the task', async () => {
    const timers = manualTimers();
    const m = await mountViewer(plugin, undefined, { timers });
    close = m.close;
    const status = m.viewer.status;
    await loadHistoryPanels();
    await m.viewer.run('view.open', { view: 'core.tab.history' });
    await microtasks();
    await loadHistoryPanels();
    await microtasks();
    const waitAbort = (signal: AbortSignal) =>
      new Promise((_, reject) => signal.addEventListener('abort', () => reject(new Error('aborted'))));
    for (const at of ['part', 'task'] as const) {
      let part: Promise<unknown> | undefined;
      const task = plugin.runTask('Loading 4HHB', (ctx) => {
        part = plugin.runTask('Parsing', (p) => waitAbort(p.signal), { parent: ctx.id });
        return waitAbort(ctx.signal);
      });
      await until(() => !(plugin.models.tasks.list.value.length < 2));
      await microtasks();
      // not before the wait (config.reporting.tasks.showAfterMs)
      expect(status.taskIds.value).toEqual([]);
      timers.runAll();
      flush();
      const [root, child] = plugin.models.tasks.list.value;
      expect(status.taskIds.value).toEqual([root.id]);
      expect(status.parts(root.id).value).toEqual([child.id]);
      const pill = m.el.querySelector<HTMLElement>('[data-task]')!;
      expect(pill.textContent).toContain('Loading 4HHB');
      expect(pill.textContent).toContain('Parsing');
      const rows = [...m.el.querySelectorAll<HTMLElement>('[data-history-panel] [data-task-row]')];
      expect(rows.map((r) => r.getAttribute('data-task-row'))).toEqual([root.id, child.id]);
      if (at === 'part') rows[1].querySelector<HTMLButtonElement>('button[aria-label="Cancel Parsing"]')!.click();
      else pill.querySelector<HTMLButtonElement>('button[aria-label="Cancel Loading 4HHB"]')!.click();
      await expect(task).rejects.toMatchObject({ code: 'struct.task.aborted' });
      await expect(part).rejects.toMatchObject({ code: 'struct.task.aborted' });
      await microtasks();
      expect(plugin.models.tasks.list.value).toEqual([]);
      expect(status.taskIds.value).toEqual([]);
      expect(m.el.querySelectorAll('[data-history-panel] [data-task-row]')).toHaveLength(0);
    }
  });

  it('F-SHELL-12: an export holds the app: the overlay with its progress line and Cancel, following the task list', () => {
    const cancel = vi.fn(() => true);
    type T = { id: string; label: string; cancellable: boolean; started: number; holds?: boolean; progress?: unknown };
    const tasks = new State<T[]>([]);
    const fake = {
      events: { command: new Subject(), history: new Subject() },
      commands: { get: () => undefined, run: vi.fn(), outcomes: new Subject() },
      config: { reporting: { tasks: { showAfterMs: 500 } } },
      models: { tasks: { list: tasks, cancel } },
    } as unknown as StructPlugin;
    const timers = manualTimers();
    const b = statusBridge(fake, { timers });
    const exporting = (id: string, done: number): T => ({
      id,
      label: 'Export image…',
      cancellable: true,
      started: 0,
      holds: true,
      progress: { current: done, max: 8, label: `Rendering ${done + 1} of 8 tiles` },
    });
    tasks.set([exporting('run:1', 2)]);
    // past the overlay's wait (viewer › Stage › Busy)
    expect(b.busy.value).toBeUndefined();
    timers.runAll();
    expect(b.busy.value).toMatchObject({ label: 'Rendering 3 of 8 tiles', progress: 0.25 });
    // the overlay's, not the pill's
    expect(b.status.taskIds.value).toEqual([]);
    b.busy.value?.cancel?.();
    expect(cancel).toHaveBeenCalledWith('run:1');
    tasks.set([exporting('run:2', 4)]);
    timers.runAll();
    b.busy.value?.cancel?.();
    expect(cancel).toHaveBeenLastCalledWith('run:2');
    tasks.set([]);
    expect(b.busy.value).toBeUndefined();
    b.dispose();
  });

  it("the overlay is the task's choice (`holds`), after `viewerSpec.busy.showAfterMs`: a holding command shows it with Cancel, the same run with `holds: false` and a plain 3 s task only the pill", async () => {
    const timers = manualTimers();
    const ctl = new AbortController();
    const off = await plugin.extensions.mount({
      id: 'test-holds',
      title: 'Holds',
      commands: () => [
        {
          id: 'test.align',
          title: 'Aligning',
          category: 'Test',
          effect: 'view',
          holds: true,
          run: (_a: object, _c: unknown, signal: AbortSignal) =>
            new Promise((_, reject) => signal.addEventListener('abort', () => reject(new Error('aborted')))),
        },
      ],
    } as never);
    const b = statusBridge(plugin, { timers });
    const run = (id: string, options: object = {}) =>
      (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<unknown> }).run(id, {}, options);
    const listed = async () => {
      await until(() => !(plugin.models.tasks.list.value.length === 0));
    };
    try {
      // a holding command: nothing before the wait, the overlay after it, its Cancel the run's
      const held = run('test.align');
      await listed();
      await microtasks();
      expect(b.busy.value).toBeUndefined();
      timers.runAll();
      expect(b.busy.value).toMatchObject({ label: 'Aligning' });
      expect(b.status.taskIds.value).toEqual([]);
      b.busy.value!.cancel!();
      await held;
      await plugin.settle();
      expect(b.busy.value).toBeUndefined();
      // the same command, the run's `holds: false`: the pill, never the overlay
      const plain = run('test.align', { holds: false, signal: ctl.signal });
      await listed();
      timers.runAll();
      expect(b.busy.value).toBeUndefined();
      expect(b.status.taskIds.value).toHaveLength(1);
      ctl.abort();
      await plain;
      await plugin.settle();
      // a task that does not hold (a load), 3 s: the pill with Cancel only
      const load = new AbortController();
      const long = plugin.runTask(
        'Loading 4V6X',
        (c) => new Promise((_, reject) => c.signal.addEventListener('abort', () => reject(new Error('aborted')))),
        { signal: load.signal },
      );
      await listed();
      timers.runAll();
      expect(b.busy.value).toBeUndefined();
      expect(b.status.tasks.value.map((t) => [t.label, !!t.abort])).toEqual([['Loading 4V6X', true]]);
      load.abort();
      await long.catch(() => undefined);
    } finally {
      b.dispose();
      await off();
    }
  });

  it('a quiet load (viewer › Stage › Busy): a 300 ms load shows nothing, a 3 s one its pill with Cancel after the wait; never the busy overlay, nothing inert, Scene after it at once', async () => {
    const timers = manualTimers();
    const m = await mountViewer(plugin, undefined, { timers });
    close = m.close;
    const status = m.viewer.status;
    // what would dim the panels: the busy overlay, or the shell's layout held inert under it
    const held = () =>
      !!m.el.querySelector('[role="alertdialog"]') || !!m.el.querySelector('[data-msui-view]')?.closest('[inert]');
    expect(m.viewer.shell.card.value).toBeUndefined();
    // a short load: done before the wait, nothing shown
    let finish: (() => void) | undefined;
    const short = plugin.runTask('Loading 1CBS', () => new Promise<void>((r) => (finish = r)));
    await until(() => !!finish);
    await microtasks();
    expect(status.taskIds.value).toEqual([]);
    expect(held()).toBe(false);
    finish!();
    await short;
    timers.runAll();
    await microtasks();
    expect(status.taskIds.value).toEqual([]);
    expect(held()).toBe(false);
    // a long load: its pill with Cancel once past the wait (config.reporting.tasks.showAfterMs), never a dim
    const long = plugin.runTask(
      'Loading 4V6X',
      (ctx) => new Promise((_, reject) => ctx.signal.addEventListener('abort', () => reject(new Error('aborted')))),
    );
    await until(() => !(plugin.models.tasks.list.value.length < 1));
    await microtasks();
    timers.runAll();
    flush();
    const pill = m.el.querySelector<HTMLElement>('[data-task]')!;
    expect(pill.textContent).toContain('Loading 4V6X');
    expect(held()).toBe(false);
    timers.runAll();
    flush();
    expect(m.el.querySelector('[role="alertdialog"]')).toBeNull();
    pill.querySelector<HTMLButtonElement>('button[aria-label="Cancel Loading 4V6X"]')!.click();
    await expect(long).rejects.toMatchObject({ code: 'struct.task.aborted' });
    await microtasks();
    // a person's load from Home: Scene takes its place at once, no fade the load's first draw could hold part-way
    await m.viewer.run('view.open', { view: 'core.tab.home' });
    await microtasks();
    // no polymer: no sequence band joins the layout, so Scene replaces Home in the panel's group (as when the band
    // comes later, a large load's case)
    const cif = ligandsCif(2)
      .replace(/^ATOM .*\n/m, '')
      .replace("1 polymer 'protein'\n", '');
    // every fade a view frame was given while it loaded, marked as it is put in (the mark goes a frame later in jsdom:
    // watched, not read after)
    const faded: string[] = [];
    const fades = (el: Element) => el.getAttribute('data-reveal') === 'fade' && el.matches('[data-msui-view]');
    const watch = new MutationObserver((records) => {
      for (const r of records) {
        const els = r.type === 'childList' ? [...r.addedNodes].filter((n) => n instanceof Element) : [r.target];
        for (const el of els as Element[]) if (fades(el)) faded.push(el.getAttribute('data-msui-view')!);
      }
    });
    watch.observe(m.el, { subtree: true, childList: true, attributes: true, attributeFilter: ['data-reveal'] });
    await plugin.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'person' });
    await plugin.settle();
    await microtasks();
    watch.disconnect();
    expect(m.el.querySelector('[data-msui-view="core.tab.scene"]')).not.toBeNull();
    expect(faded).toEqual([]);
    expect(held()).toBe(false);
  });

  it('F-SHELL-13: the glass mark after the stage is empty and idle a while; none while loading; gone when loaded', async () => {
    vi.useFakeTimers();
    const m = await mountViewer(plugin);
    close = m.close;
    const stage = m.viewer.stage;
    expect(stage.empty.value).toBe(true);
    expect(stage.mark.value).toBe('gone');
    // the layout's write (a run: busy a moment) restarts the wait; idle 700 ms after it, the mark
    await vi.advanceTimersByTimeAsync(200);
    await vi.advanceTimersByTimeAsync(800);
    expect(stage.mark.value).toBe('in');
    vi.useRealTimers();
    await load1cbs(plugin);
    expect(stage.empty.value).toBe(false);
    expect(stage.mark.value).not.toBe('in');
  });

  it("F-SHELL-14: the chrome's ink follows the canvas's background, apart from the UI's theme", async () => {
    const m = await mountViewer(plugin);
    close = m.close;
    await run('settings.set', { area: 'layout', values: { theme: 'light' } });
    // the person's background (the theme's follows only over one nobody set, viewer › Themes)
    await plugin.commands.run('canvas.set', { look: { background: { color: 0x000000 } } }, { origin: 'person' });
    flush();
    expect(m.viewer.theme.value).toBe('light');
    expect(m.viewer.stage.ink.value.theme).toBe('dark');
    await plugin.commands.run('canvas.set', { look: { background: { color: 0xffffff } } }, { origin: 'person' });
    expect(m.viewer.stage.ink.value.theme).toBe('light');
    await run('settings.set', { area: 'layout', values: { theme: 'auto' } });
  });

  it('F-SHELL-15: ctrl+wheel and pinch zoom the canvas only over it; over a panel the page zooms', async () => {
    const m = await mountViewer(plugin);
    close = m.close;
    await run('view.open', { view: 'scene' });
    flush();
    const wheel = (el: Element) => {
      const e = new WheelEvent('wheel', { ctrlKey: true, deltaY: 10, bubbles: true, cancelable: true });
      el.dispatchEvent(e);
      return e.defaultPrevented;
    };
    expect(wheel(m.el.querySelector('[data-struct-canvas]')!)).toBe(true);
    expect(wheel(m.el.querySelector('[data-msui-view="core.tab.scene"]')!)).toBe(false);
  });

  it('F-SHELL-16: extensions add sections to a place and tabs shown only while they apply, never rail buttons of their own', async () => {
    const shown = new State(false);
    const d = DefaultStructViewerSpec();
    const spec: StructViewerSpec = {
      ...d,
      places: [
        ...d.places,
        { place: 'selection-section', id: 'ext.section.membrane', label: 'Membrane', view: domView(() => null) },
        {
          place: 'rail-tab',
          id: 'ext.tab.console',
          label: 'Console',
          icon: 'terminal',
          when: () => shown,
          view: domView(() => null),
        },
      ],
    };
    const m = await mountViewer(plugin, spec);
    close = m.close;
    expect(m.viewer.shell.sections('selection-section').value.map((s) => s.id)).toEqual(['ext.section.membrane']);
    const labels = () => [...m.el.querySelectorAll('nav button[aria-label]')].map((b) => b.getAttribute('aria-label'));
    expect(labels()).not.toContain('Console');
    shown.set(true);
    flush();
    // a conditional tab joins the work, before the foot ('...' in the default order)
    expect(labels().indexOf('Console')).toBe(labels().indexOf('Export') + 1);
  });

  it("F-SHELL-17: a stage pane in the panel's place, popped out at the stage's top right, its box kept, docked back", async () => {
    const timers = manualTimers();
    const d = DefaultStructViewerSpec();
    const spec: StructViewerSpec = {
      ...d,
      places: [
        ...d.places,
        {
          place: 'stage-pane',
          id: 'ext.pane.pae',
          label: 'Predicted aligned error',
          icon: 'layout-grid',
          view: domView(() => null),
        },
      ],
    };
    const m = await mountViewer(plugin, spec, { timers });
    close = m.close;
    const shell = m.viewer.shell;
    shell.setArea(1000, 700);
    await run('view.open', { view: 'pae' });
    await microtasks();
    expect(viewOpen(shell.layout.value, 'ext.pane.pae')).toBe(true);
    expect((await run('view.pop-out', { pane: 'pae' })).ok).toBe(true);
    const win = () => shell.layout.value.windows.find((w) => w.group.views.includes('ext.pane.pae'));
    expect(win()?.rect).toEqual({ x: 568, y: 12, width: 420, height: 480 });
    expect(findView(shell.layout.value, 'ext.pane.pae')?.window).toBeDefined();
    // the person moves it: the box is kept for the pane
    shell.setWindowRect(win()!.group.id, { x: 100, y: 40, width: 400, height: 400 });
    timers.runAll();
    await plugin.settle();
    const kept = () =>
      (plugin.models.settings.group('layout').value as { shell?: { places?: Record<string, { floating: boolean }> } })
        .shell?.places;
    expect(kept()?.['ext.pane.pae']).toMatchObject({ floating: true, rect: { x: 100, y: 40 } });
    expect((await run('view.dock', { pane: 'pae' })).ok).toBe(true);
    await microtasks();
    expect(viewOpen(shell.layout.value, 'ext.pane.pae')).toBe(true);
    await run('view.pop-out', { pane: 'pae' });
    expect(win()?.rect).toMatchObject({ x: 100, y: 40 });
    const r = await plugin.commands.run('view.pop-out', { pane: 'scene' });
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.viewer.not-a-pane' } });
  });

  it('F-SHELL-17: a pane reopens where the person left it; Reset layout forgets it; stagePane.open floats a new one', async () => {
    const d = DefaultStructViewerSpec();
    const pane = (id: string, label: string) =>
      ({ place: 'stage-pane', id, label, icon: 'layout-grid', view: domView(() => null) }) as const;
    const m = await mountViewer(
      plugin,
      { ...d, places: [...d.places, pane('ext.pane.pae', 'PAE')] },
      { timers: manualTimers() },
    );
    close = m.close;
    const shell = m.viewer.shell;
    shell.setArea(1000, 700);
    const floating = () => shell.layout.value.windows.some((w) => w.group.views.includes('ext.pane.pae'));
    await run('view.open', { view: 'pae' });
    await run('view.pop-out', { pane: 'pae' });
    await run('view.close', { pane: 'pae' });
    // closed where it was (the shell's one close rule): hidden in its window, not open
    expect(viewOpen(shell.layout.value, 'ext.pane.pae')).toBe(false);
    await run('view.open', { view: 'pae' });
    await microtasks();
    expect(floating()).toBe(true);
    await run('view.reset-layout');
    await run('view.open', { view: 'pae' });
    await microtasks();
    expect(floating()).toBe(false);
    expect(viewOpen(shell.layout.value, 'ext.pane.pae')).toBe(true);
    await m.close();
    const f = await mountViewer(
      plugin,
      { ...d, places: [...d.places, pane('ext.pane.pae', 'PAE')], stagePane: { open: 'floating' } },
      { timers: manualTimers() },
    );
    close = f.close;
    f.viewer.shell.setArea(1000, 700);
    await run('view.open', { view: 'pae' });
    expect(f.viewer.shell.layout.value.windows.some((w) => w.group.views.includes('ext.pane.pae'))).toBe(true);
  });

  it('F-SHELL-17: the top right taken (the hover label there): before the stage is measured, and on a narrow one, the pane takes the next free corner', async () => {
    const d = DefaultStructViewerSpec();
    const pane = (id: string) => ({
      place: 'stage-pane',
      id,
      label: id,
      icon: 'layout-grid',
      view: domView(() => null),
    });
    const m = await mountViewer(
      plugin,
      {
        ...d,
        hoverLabel: 'top-right',
        places: [...d.places, pane('ext.pane.a'), pane('ext.pane.b')],
      } as StructViewerSpec,
      { timers: manualTimers() },
    );
    close = m.close;
    const shell = m.viewer.shell;
    const { inset } = DefaultStagePaneBox;
    const win = (id: string) => shell.layout.value.windows.find((w) => w.group.views.includes(id))!.rect;
    // not measured: the shell's 1200 x 800 (its fallback), the top left
    await run('view.open', { view: 'ext.pane.a' });
    await run('view.pop-out', { pane: 'ext.pane.a' });
    expect(win('ext.pane.a')).toMatchObject({ x: inset, y: inset });
    // narrower than the box and its insets: the left and the right coincide, still the top row
    await run('view.close', { pane: 'ext.pane.a' });
    shell.setArea(430, 700);
    await run('view.open', { view: 'ext.pane.b' });
    await run('view.pop-out', { pane: 'ext.pane.b' });
    expect(win('ext.pane.b').y).toBe(inset);
  });

  it("F-SHELL-17: a reset the shell refuses keeps the panes' boxes; a reset undone brings them back", async () => {
    const d = DefaultStructViewerSpec();
    const pane = {
      place: 'stage-pane',
      id: 'ext.pane.pae',
      label: 'PAE',
      icon: 'layout-grid',
      view: domView(() => null),
    };
    const m = await mountViewer(plugin, { ...d, places: [...d.places, pane] } as StructViewerSpec, {
      timers: manualTimers(),
    });
    close = m.close;
    const shell = m.viewer.shell;
    shell.setArea(1000, 700);
    const person = (id: string) =>
      (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<{ ok: boolean }> }).run(
        id,
        {},
        { origin: 'person' },
      );
    const win = () => shell.layout.value.windows.find((w) => w.group.views.includes('ext.pane.pae'));
    const box = { x: 100, y: 40, width: 400, height: 400 };
    await run('view.open', { view: 'pae' });
    await run('view.pop-out', { pane: 'pae' });
    shell.setWindowRect(win()!.group.id, box);
    await run('view.dock', { pane: 'pae' });
    // locked: the person's reset refused, the box kept
    shell.locked.set(true);
    await person('view.reset-layout');
    shell.locked.set(false);
    await run('view.pop-out', { pane: 'pae' });
    expect(win()?.rect).toEqual(box);
    await run('view.dock', { pane: 'pae' });
    // reset, then undone: the box comes back with the layout
    expect((await person('view.reset-layout')).ok).toBe(true);
    expect(shell.undoLayout()).toBe(true);
    await run('view.pop-out', { pane: 'pae' });
    expect(win()?.rect).toEqual(box);
  });

  it("F-SHELL-17: the title bar's Pop out, Dock when floating; one pane its title only, tabs from two", async () => {
    const d = DefaultStructViewerSpec();
    const pane = (id: string, label: string) =>
      ({ place: 'stage-pane', id, label, icon: 'layout-grid', view: domView(() => null) }) as const;
    const m = await mountViewer(
      plugin,
      {
        ...d,
        places: [
          ...d.places,
          pane('ext.pane.pae', 'PAE'),
          pane('ext.pane.rama', 'Ramachandran'),
          pane('ext.pane.contacts', 'Contact map'),
        ],
      },
      { timers: manualTimers() },
    );
    close = m.close;
    const shell = m.viewer.shell;
    shell.setArea(1000, 700);
    // the panel: the docked frame showing now (viewer › Layout: a pane docks as every side panel)
    const card = () => m.el.querySelector<HTMLElement>('[data-placement="docked"]');
    const button = (root: Element | null, name: string) =>
      root?.querySelector<HTMLButtonElement>(`button[aria-label="${name}"]`) ?? null;
    await run('view.open', { view: 'pae' });
    await microtasks();
    expect(button(card(), 'Pop out over the canvas')).toBeTruthy();
    expect(card()?.querySelector('[data-struct-pane-tabs]')).toBeNull();
    await run('view.open', { view: 'rama' });
    await microtasks();
    const tabs = card()?.querySelector('[data-struct-pane-tabs]');
    expect([...(tabs?.querySelectorAll('button') ?? [])].map((b) => b.textContent?.trim())).toEqual([
      'PAE',
      'Ramachandran',
    ]);
    // a name of two words: the names no longer fit a strip, a labelled select (ui styles §5, when a strip fits)
    await run('view.open', { view: 'contacts' });
    await microtasks();
    const plot = card()?.querySelector('[data-struct-pane-tabs] button[aria-label="Plot"]');
    expect(card()?.querySelector('[data-struct-pane-tabs] [role=radiogroup]')).toBeNull();
    expect(plot?.getAttribute('aria-haspopup')).toBe('listbox');
    expect(plot?.textContent).toContain('Contact map');
    // a pick opens that pane: its body's select follows the pane shown
    (plot as HTMLButtonElement).click();
    flush();
    [...document.querySelectorAll<HTMLElement>('[role=option]')].find((o) => o.textContent === 'PAE')!.click();
    await plugin.settle();
    await microtasks();
    expect(viewOpen(shell.layout.value, 'ext.pane.pae')).toBe(true);
    expect(card()?.querySelector('[data-struct-pane-tabs] button[aria-label="Plot"]')?.textContent).toContain('PAE');
    // no Back to the panel: its ✕ hides it, the panel it was opened over shown again (shell §2, hidden views)
    expect(button(card(), 'Back to the panel')).toBeNull();
    await run('view.close', { pane: 'pae' });
    await microtasks();
    expect(shell.shows('ext.pane.pae')).toBe(false);
    await run('view.open', { view: 'pae' });
    button(card(), 'Pop out over the canvas')!.click();
    await plugin.settle();
    await microtasks();
    const win = m.el.querySelector('[data-window]');
    expect(button(win, "Dock in the panel's place")).toBeTruthy();
  });

  it("the rail's corner slot takes a part's item (the command menu, core.rail.commands), as the rail's last button", async () => {
    const m = await mountViewer(plugin, DefaultStructViewerSpec());
    close = m.close;
    const labels = [...m.el.querySelectorAll('nav button[aria-label]')].map((b) => b.getAttribute('aria-label'));
    expect(labels.at(-1)).toBe('Search commands');
  });

  it('a name two views end in is refused naming both', async () => {
    const d = DefaultStructViewerSpec();
    const m = await mountViewer(plugin, {
      ...d,
      places: [
        ...d.places,
        { place: 'rail-tab', id: 'ext.tab.scene', label: 'Other', icon: 'layers', view: domView(() => null) },
      ],
    });
    close = m.close;
    const r = await plugin.commands.run('view.open', { view: 'scene' });
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.viewer.ambiguous-view' } });
    expect((await run('view.open', { view: 'core.tab.scene' })).ok).toBe(true);
  });

  it('a narrow stage whose band’s lens reads the hover shows no label of it; a hover on the canvas has one', () => {
    const current = new State<any>(undefined, () => false);
    const fake = fakePlugin(current);
    const stage = new StageModel();
    const stop = bindStage(fake, stage);
    const over = (surface: string) => current.set({ label: `${surface} 12`, lines: [{ text: '12' }], surface });
    const shows = () => stage.hover.lines.value.length > 0;
    bandLensShows(fake).set(true);
    over('sequence');
    expect(shows()).toBe(true);
    stage.setSize(400, 500);
    expect(shows()).toBe(false);
    over('canvas');
    expect(shows()).toBe(true);
    over('sequence');
    expect(shows()).toBe(false);
    bandLensShows(fake).set(false);
    expect(shows()).toBe(true);
    stop();
    stage.dispose();
  });

  it('the hover path: the same hover again writes nothing on the stage (nothing new allocated)', () => {
    const current = new State<{ label: string; lines: { text: string }[] } | undefined>(undefined, () => false);
    const fake = fakePlugin(current);
    const stage = new StageModel();
    const set = vi.spyOn(stage, 'setHover');
    const stop = bindStage(fake, stage);
    const h = { label: 'ALA 12', lines: [{ text: 'ALA 12' }] };
    current.set(h);
    current.set(h);
    current.set({ ...h });
    expect(set).toHaveBeenCalledTimes(1);
    current.set(undefined);
    expect(set).toHaveBeenCalledTimes(2);
    stop();
    stage.dispose();
  });
});
