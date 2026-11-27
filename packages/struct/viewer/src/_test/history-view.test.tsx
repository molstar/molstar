/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { flush } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { loadHistoryPanels } from '../views/history/history-tab.js';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';

// History in jsdom (viewer › History and Log): the steps over `plugin.models.history`, every control a command.

let plugin: StructPlugin;
let el: HTMLElement;
let close: () => Promise<void>;
const ran: string[] = [];
beforeAll(async () => {
  plugin = await defaultPlugin();
  ({ el, close } = await mountViewer(plugin));
  plugin.on('command', (e) => {
    if (e.id.startsWith('history.'))
      ran.push(`${e.id}${'step' in (e.args as object) ? ` ${(e.args as { step: number }).step}` : ''}`);
  });
});
afterAll(async () => {
  await close();
  await plugin.dispose();
});

/** The rows a virtual list shows, in its order (its rows are placed by their transforms). */
function shown(selector: string): HTMLElement[] {
  const offset = (e: Element) => {
    const row = e.closest<HTMLElement>('[style*="translateY"]');
    const m = row ? /translateY\((-?[\d.]+)px\)/.exec(row.style.transform) : null;
    return m ? Number.parseFloat(m[1]) : 0;
  };
  return [...el.querySelectorAll<HTMLElement>(selector)]
    .filter((e) => !e.closest('[hidden]'))
    .map((e, i) => ({ e, i, y: offset(e) }))
    .sort((a, b) => a.y - b.y || a.i - b.i)
    .map((x) => x.e);
}
const panel = () => el.querySelector<HTMLElement>('[data-history-panel]')!;
const rows = () => shown('[data-history-panel] [data-state]');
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
    expect(button(panel(), 'Undo')?.disabled).toBe(true);
  });

  it('three steps oldest first under Start, the latest current, each with who ran it and its target', async () => {
    await load1cbs(plugin);
    // the load is a step of its own, with its runs (the preset) under it
    await quiet();
    expect(states()).toEqual(['done', 'current', 'run', 'run']);
    expect(rows()[1].textContent).toContain('The page');
    plugin.models.history.clear();
    await run('representation.color-by', { target: 'all', theme: 'chain-id' });
    await run('representation.color-by', { target: 'all', theme: 'element-symbol' });
    await run('representation.color-by', { target: 'all', theme: 'secondary-structure' });
    await quiet();
    expect(labels()).toEqual(['Start', 'Color by', 'Color by', 'Color by']);
    expect(states()).toEqual(['done', 'done', 'done', 'current']);
    // what each changed and who ran it
    expect(rows()[3].textContent).toContain('all · You · ');
    expect(button(panel(), 'Undo')?.getAttribute('data-tip')).toContain('Undo ');
  });

  it('Undo twice through history.undo, the undone steps muted with Redo to; Undo to the first through history.go', async () => {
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
});
