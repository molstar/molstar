/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { flush } from '@molstar/ui/dom';
import { shownInOrder } from '@molstar/ui/testing/virtual-list';
import type { StructPlugin } from '@molstar/struct-plugin';
import { afterAll, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { DefaultStructViewerSpec, type StructViewer } from '../index.js';
import { loadHistoryPanels } from '../views/history/history-tab.js';
import { defaultPlugin, key, load1cbs, microtasks, mountViewer } from './fixture.js';

// History in jsdom (viewer › History and Log): the steps over `plugin.models.history`, every control a command.

let plugin: StructPlugin;
let el: HTMLElement;
let close: () => Promise<void>;
let viewer: StructViewer;
const ran: string[] = [];
const opened: string[] = [];
beforeAll(async () => {
  plugin = await defaultPlugin();
  ({ el, close, viewer } = await mountViewer(plugin));
  plugin.on('command', (e) => {
    if (e.id === 'view.open') opened.push((e.args as { view: string }).view);
    if (e.id.startsWith('history.'))
      ran.push(`${e.id}${'step' in (e.args as object) ? ` ${(e.args as { step: number }).step}` : ''}`);
  });
});
// each test starts from an empty session, history and an unfiltered Log, in whatever order the file runs
beforeEach(async () => {
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
  plugin.models.history.clear();
  plugin.models.log.setFilter({});
  ran.length = 0;
  opened.length = 0;
  await quiet();
});
afterAll(async () => {
  await close();
  await plugin.dispose();
});

const panel = () => el.querySelector<HTMLElement>('[data-history-panel]')!;
const rows = () => shownInOrder(el, '[data-history-panel] [data-state]');
const labels = () => rows().map((r) => r.querySelector('[data-tip-part]')?.textContent);
const states = () => rows().map((r) => r.getAttribute('data-state'));
const run = (id: string, args: object) =>
  (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<unknown> }).run(id, args, {
    origin: 'person',
  });
const button = (root: ParentNode, name: string) =>
  [...root.querySelectorAll<HTMLButtonElement>('button')].find(
    (b) => b.getAttribute('aria-label') === name || b.getAttribute('data-tip') === name,
  );

async function quiet() {
  await plugin.settle();
  await microtasks();
  flush();
}

/** The history cleared, then three Color by steps on the loaded structure. */
async function threeColorSteps() {
  plugin.models.history.clear();
  await run('representation.color-by', { target: 'all', theme: 'chain-id' });
  await run('representation.color-by', { target: 'all', theme: 'element-symbol' });
  await run('representation.color-by', { target: 'all', theme: 'secondary-structure' });
  await quiet();
}

async function openTab() {
  await loadHistoryPanels();
  expect((await plugin.commands.run('view.open', { view: 'core.tab.history' })).ok).toBe(true);
  await microtasks();
  await loadHistoryPanels();
  await quiet();
}

describe('History (viewer › History and Log)', () => {
  it('replaces the stand-in; empty: "Nothing has happened yet."', async () => {
    await openTab();
    expect(panel()).toBeTruthy();
    expect(el.textContent).not.toContain('Nothing done yet.');
    expect(panel().textContent).toContain('Nothing has happened yet.');
    expect(button(panel(), 'Undo')?.getAttribute('aria-disabled')).toBe('true');
  });

  it('three steps oldest first under Start, the latest current, each with who ran it and its target', async () => {
    await openTab();
    await load1cbs(plugin);
    // the load is a step of its own, with its runs (the preset) under it: the one saying the step's own title left out
    await quiet();
    expect(states()).toEqual(['done', 'current', 'run']);
    expect(labels()[1]).not.toBe(labels()[2]);
    expect(rows()[1].textContent).toContain('The page');
    await threeColorSteps();
    // what was done to what (plugin › History, Step labels), then who ran it
    expect(labels()).toEqual([
      'Start',
      'Color all by chain ID',
      'Color all by element symbol',
      'Color all by secondary structure',
    ]);
    expect(states()).toEqual(['done', 'done', 'done', 'current']);
    expect(rows()[3].textContent).toContain('You · ');
    expect(rows()[3].textContent).not.toContain('all · You');
    expect(button(panel(), 'Undo')?.getAttribute('data-tip')).toContain('Undo ');
  });

  it('Undo twice through history.undo, the undone steps muted with Redo to; Undo to the first through history.go', async () => {
    await load1cbs(plugin);
    await threeColorSteps();
    await openTab();
    ran.length = 0;
    button(panel(), 'Undo')!.click();
    await quiet();
    button(panel(), 'Undo')!.click();
    await quiet();
    expect(states()).toEqual(['done', 'current', 'undone', 'undone']);
    expect(rows()[3].querySelector('button')?.getAttribute('aria-label')).toMatch(/^Redo to /);
    expect(button(panel(), 'Redo')?.getAttribute('data-tip')).toMatch(/^Redo /);
    // Redo to the last, then Undo to the first: one move each, by step
    const last = plugin.models.history.redoable.value.at(-1)!;
    rows()[3].querySelector<HTMLButtonElement>('button')!.click();
    await quiet();
    expect(states()).toEqual(['done', 'done', 'done', 'current']);
    const first = plugin.models.history.steps.value.at(-1)!;
    rows()[1].querySelector<HTMLButtonElement>('button')!.click();
    await quiet();
    expect(states()).toEqual(['done', 'current', 'undone', 'undone']);
    // Start: before every step
    rows()[0].querySelector<HTMLButtonElement>('button')!.click();
    await quiet();
    expect(states()[0]).toBe('current');
    expect(ran).toEqual([
      'history.undo',
      'history.undo',
      `history.go ${last.id}`,
      `history.go ${first.id}`,
      'history.go 0',
    ]);
  });

  it('the Log under the steps in one panel: every message with its detail and code, a repeat as one entry with its count', async () => {
    await openTab();
    // no card of its own, no Log button: it is the panel's lower part
    expect(button(panel(), 'Log')).toBeUndefined();
    const log = panel().querySelector<HTMLElement>('[data-log-panel]')!;
    expect(log).toBeTruthy();
    expect(panel().querySelector('[data-history-steps]')!.compareDocumentPosition(log)).toBe(
      Node.DOCUMENT_POSITION_FOLLOWING,
    );
    const w = plugin.models.log.write({
      text: 'Skipped 3 residues',
      kind: 'warning',
      source: 'data',
      code: 'struct.test.skip',
      detail: 'They have no coordinates.',
      action: { label: 'Show', command: 'view.open', params: { view: 'core.tab.scene' } },
    });
    plugin.models.log.repeat(w.id);
    plugin.models.log.flush();
    await quiet();
    const row = shownInOrder(el, '[data-log-panel] [data-kind]').find((r) =>
      r.textContent?.includes('Skipped 3 residues'),
    )!;
    expect(row.textContent).toContain('They have no coordinates. · struct.test.skip · data');
    expect(row.textContent).toContain('×2');
    expect(log.querySelector('input[aria-label="Filter the log"]')).toBeTruthy();
    // its action is a command
    [...row.querySelectorAll('button')].find((b) => b.textContent === 'Show')!.click();
    await quiet();
    expect(opened.at(-1)).toBe('core.tab.scene');
  });

  it('the divider between the steps and the Log moves by key, its share kept in the layout store and shown again', async () => {
    await run('settings.set', { area: 'layout', values: { history: { log: 0.3 } } });
    await openTab();
    const divider = panel().querySelector<HTMLElement>('[role="separator"][aria-label="Resize the log"]')!;
    expect(divider).toBeTruthy();
    expect(divider.getAttribute('aria-valuenow')).toBe('30');
    divider.dispatchEvent(new KeyboardEvent('keydown', { key: 'End', bubbles: true, cancelable: true }));
    await quiet();
    // jsdom lays nothing out: the room unmeasured, End is all of it
    expect((plugin.models.settings.group('layout').value.history as { log: number }).log).toBe(1);
    expect(divider.getAttribute('aria-valuenow')).toBe('100');
    // a share of before kept: closed and opened again, at it
    await run('settings.set', { area: 'layout', values: { history: { log: 0.4 } } });
    await plugin.commands.run('view.open', { view: 'core.tab.scene' });
    await openTab();
    expect(
      panel().querySelector('[role="separator"][aria-label="Resize the log"]')!.getAttribute('aria-valuenow'),
    ).toBe('40');
  });

  it('the status line’s failure opens History at the Log’s problems (Show), the failure logged once', async () => {
    const before = plugin.models.log.entries.value.length;
    await run('data.load-url', { url: 'fixture:missing.cif' });
    await quiet();
    plugin.models.log.flush();
    const added = plugin.models.log.entries.value.slice(before).filter((e) => e.kind === 'error');
    expect(added.map((e) => e.code)).toContain('struct.data.load-failed');
    expect(added.filter((e) => e.code === 'struct.data.load-failed')).toHaveLength(1);
    plugin.models.log.setFilter({});
    const show = viewer.status.current.value?.actions?.find((a) => a.label === 'Show');
    show!.run();
    await quiet();
    expect(opened.at(-1)).toBe('core.tab.history');
    expect(plugin.models.log.filter.value).toEqual({ kinds: ['warning', 'error'] });
    plugin.models.log.setFilter({});
  });

  it('the retired Log card’s id and name open History (a script, a link, an old kept layout)', async () => {
    await plugin.commands.run('view.open', { view: 'core.tab.scene' });
    await quiet();
    for (const name of ['core.card.log', 'log']) {
      await plugin.commands.run('view.open', { view: 'core.tab.scene' });
      expect((await plugin.commands.run('view.open', { view: name })).ok, name).toBe(true);
      await loadHistoryPanels();
      await quiet();
      expect(viewer.shell.card.value).toBeUndefined();
      expect(panel().querySelector('[data-log-panel]'), name).toBeTruthy();
    }
  });

  it('a failed command’s entry in the Log has Retry, which runs the command again with its arguments', async () => {
    await run('data.load-url', { url: 'fixture:missing.cif' });
    plugin.models.log.setFilter({});
    await openTab();
    plugin.models.log.flush();
    await quiet();
    const rows = shownInOrder(el, '[data-log-panel] [data-kind="error"]');
    const row = rows.filter((r) => r.textContent?.includes('The load failed')).at(-1)!;
    const retry = [...row.querySelectorAll('button')].find((b) => b.textContent === 'Retry')!;
    expect(retry.hidden).toBe(false);
    const loads: unknown[] = [];
    const off = plugin.on('command', (e) => {
      if (e.id === 'data.load-url') loads.push(e.args);
    });
    retry.click();
    await quiet();
    off();
    expect(loads).toEqual([{ url: 'fixture:missing.cif' }]);
  });
});

describe('opened from the status line, History takes the focus (viewer › Stage › Status)', () => {
  /** A press as a person's: the focus on the button first. */
  const press = async (b: HTMLElement) => {
    b.focus();
    b.click();
    await quiet();
    // the frames the entry and the row take the focus in
    await vi.waitFor(() => expect(panel().contains(document.activeElement)).toBe(true));
  };

  it('a failure’s Show: its entry whole; Escape goes to its row, the message being gone', async () => {
    await run('data.load-url', { url: 'fixture:missing.cif' });
    await press([...el.querySelectorAll('button')].find((b) => b.textContent === 'Show')!);
    const whole = panel().querySelector('[data-log-whole]')!;
    expect(document.activeElement).toBe(whole);
    expect(whole.textContent).toContain('The load failed');
    key(whole, 'Escape');
    await quiet();
    expect(panel().querySelector('[data-log-whole]')).toBeNull();
    expect(document.activeElement!.closest('[data-log-entry]')!.textContent).toContain('The load failed');
  });

  it('a running task’s pill: its row, with History open already; Escape gives the focus back to the pill', async () => {
    viewer.status.putTask({ id: 'long', label: 'A long task' });
    await openTab();
    // it shows past its wait
    await vi.waitFor(() => expect(el.querySelector('[data-task="long"] button')).toBeTruthy());
    const pill = el.querySelector<HTMLElement>('[data-task="long"] button')!;
    await press(pill);
    expect((document.activeElement as HTMLElement).dataset.taskRow).toBe('long');
    key(document.activeElement!, 'Escape');
    expect(document.activeElement).toBe(pill);
    viewer.status.removeTask('long');
  });
});

describe('the Log’s filter kept (viewer › History and Log)', () => {
  it('a person’s choice is kept in the layout store and read back when the viewer is made; a Show’s is not', async () => {
    const p = await defaultPlugin();
    const first = await mountViewer(p);
    try {
      expect((await p.commands.run('view.open', { view: 'core.tab.history' })).ok).toBe(true);
      await loadHistoryPanels();
      await microtasks();
      flush();
      const log = first.el.querySelector<HTMLElement>('[data-log-panel]')!;
      button(log, 'Errors')!.click();
      await p.settle();
      expect((p.models.settings.group('layout').value.history as { filter: unknown }).filter).toEqual({
        kinds: ['error'],
      });
      // a status line's Show sets the problems, not kept
      p.models.log.setFilter({ kinds: ['warning', 'error'] });
      await p.settle();
      expect((p.models.settings.group('layout').value.history as { filter: unknown }).filter).toEqual({
        kinds: ['error'],
      });
    } finally {
      await first.close();
    }
    p.models.log.setFilter({});
    const second = await mountViewer(p);
    try {
      expect(p.models.log.filter.value).toEqual({ kinds: ['error'] });
    } finally {
      await second.close();
      await p.dispose();
    }
  });
});

describe('the Log’s kept filter followed', () => {
  it('applied when the layout setting arrives after the viewer is made; another layout write leaves a Show’s alone', async () => {
    const p = await defaultPlugin();
    const v = await mountViewer(p);
    try {
      expect(p.models.log.filter.value).toEqual({});
      // the store loaded late: the kept filter arrives
      await p.commands.run('settings.set', { area: 'layout', values: { history: { filter: { kinds: ['warning'] } } } });
      await p.settle();
      expect(p.models.log.filter.value).toEqual({ kinds: ['warning'] });
      // a Show sets the problems; the Log's height written after it does not put the kept filter back
      p.models.log.setFilter({ kinds: ['warning', 'error'] });
      await p.commands.run('settings.set', {
        area: 'layout',
        values: { history: { filter: { kinds: ['warning'] }, log: 220 } },
      });
      await p.settle();
      expect(p.models.log.filter.value).toEqual({ kinds: ['warning', 'error'] });
    } finally {
      await v.close();
      await p.dispose();
    }
  });
});

describe('a host spec naming the retired Log card', () => {
  it('cards and overrides naming it start the viewer: dropped, said once a name as a warning', async () => {
    const p = await defaultPlugin();
    const spec = {
      ...DefaultStructViewerSpec(),
      cards: ['core.card.log', '...'],
      overrides: { 'core.card.log': { label: 'Messages' } },
    };
    const v = await mountViewer(p, spec);
    try {
      p.models.log.flush();
      const warned = p.models.log.entries.value.filter((e) => e.code === 'struct.viewer.retired-part');
      expect(warned.map((e) => [e.kind, e.source])).toEqual([['warning', 'core.card.log']]);
      expect((await p.commands.run('view.open', { view: 'core.card.log' })).ok).toBe(true);
      await loadHistoryPanels();
      await microtasks();
      flush();
      expect(v.el.querySelector('[data-history-panel] [data-log-panel]')).toBeTruthy();
    } finally {
      await v.close();
      await p.dispose();
    }
  });

  it('a removal of it (`null`) too', async () => {
    const p = await defaultPlugin();
    const v = await mountViewer(p, { ...DefaultStructViewerSpec(), overrides: { 'core.card.log': null } });
    try {
      expect(v.viewer.shell.views.value.has('core.tab.history')).toBe(true);
    } finally {
      await v.close();
      await p.dispose();
    }
  });
});

describe('a kept layout naming the retired Log card', () => {
  it('still opens: the viewer mounts, the Log is History’s', async () => {
    const p = await defaultPlugin();
    const first = await mountViewer(p);
    const saved = JSON.parse(JSON.stringify(first.viewer.shell.save())) as {
      root: unknown;
      hidden: string[];
    };
    await first.close();
    // the old card named where a kept layout holds views: a group's list and the hidden ones
    const visit = (n: unknown): boolean => {
      const node = n as { views?: string[]; children?: unknown[] };
      if (Array.isArray(node.views)) {
        node.views.push('core.card.log');
        return true;
      }
      return (node.children ?? []).some(visit);
    };
    visit(saved.root);
    saved.hidden.push('core.card.log');
    await p.commands.run('settings.set', { area: 'layout', values: { shell: saved } });
    const second = await mountViewer(p);
    try {
      expect((await p.commands.run('view.open', { view: 'core.card.log' })).ok).toBe(true);
      await loadHistoryPanels();
      await microtasks();
      flush();
      expect(second.el.querySelector('[data-history-panel] [data-log-panel]')).toBeTruthy();
    } finally {
      await second.close();
      await p.dispose();
    }
  });
});
