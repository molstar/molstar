// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { createStructViewer, DefaultStructViewerSpec, type StructViewer } from '@molstar/struct-viewer';
import { flush, render } from '@molstar/ui/dom';
import { afterEach, describe, expect, it } from 'vitest';
import { CommandLanguage, ConsoleTabId } from '../struct-plugin.js';
import { CommandLanguageViews, loadConsole } from '../struct-viewer.js';
import { ConsoleModel } from '../struct/console-model.js';
import { ConsoleView } from '../struct/console-view.js';
import { commandLanguageModels } from '../struct/plugin.js';

// The Console on Struct* (_spec §11.2), drawn in jsdom over the default plugin and viewer with the extension's two
// parts: each state (loading, empty with examples, a line that reads, one that does not, the card, a run, a failure,
// chips, compact) and each key (Enter, Shift+Enter, ↑ ↓, Tab, Esc, Mod+I). Layout is the browser's.

const cif = readFileSync(resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif'), 'utf8');

let made: { plugin: StructPlugin; viewer: StructViewer; el: HTMLElement }[] = [];
afterEach(async () => {
  for (const m of made) {
    await m.viewer.dispose();
    await m.plugin.dispose();
    m.el.remove();
  }
  made = [];
});

const tick = async () => {
  await new Promise((r) => setTimeout(r, 0));
  flush();
};

async function open(options: { load?: boolean } = {}) {
  const plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [CommandLanguage],
  });
  const el = document.createElement('div');
  document.body.append(el);
  const viewer = await createStructViewer(plugin, el, {
    ...DefaultStructViewerSpec(),
    extensions: [CommandLanguageViews],
  });
  made.push({ plugin, viewer, el });
  if (options.load !== false) {
    const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
    expect(r.ok).toBe(true);
    await plugin.settle();
  }
  await loadConsole();
  await viewer.run('view.open', { view: ConsoleTabId });
  await plugin.extensions.load('command-language');
  await viewer.settle();
  await tick();
  const q = <T extends Element = HTMLElement>(s: string) => el.querySelector<T>(s);
  const input = q<HTMLTextAreaElement>('[data-console-input]')!;
  expect(input).toBeTruthy();
  const type = (text: string) => {
    input.value = text;
    input.setSelectionRange(text.length, text.length);
    input.dispatchEvent(new Event('input', { bubbles: true }));
    flush();
  };
  const key = (k: string, init: KeyboardEventInit = {}) => {
    input.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true, ...init }));
    flush();
  };
  const model = commandLanguageModels(plugin.models)!.console;
  const live = () => q('[data-console-live]')?.textContent ?? '';
  const settle = async () => {
    await viewer.settle();
    await plugin.settle();
    await tick();
  };
  return { plugin, viewer, el, q, input, type, key, model, live, settle };
}

describe('the Console on Struct*', () => {
  it('its rail tab is at the top with the views (after them), never at the foot with History, Settings and Help', async () => {
    const { el } = await open({ load: false });
    const labels = [...el.querySelectorAll('nav button[aria-label]')].map((b) => b.getAttribute('aria-label'));
    const at = labels.indexOf('PyMOL / VMD / ChimeraX console');
    expect(at).toBeGreaterThan(labels.indexOf('Export'));
    expect(at).toBeLessThan(labels.indexOf('History'));
    // in the rail's part of the views (`strip`), not the foot's
    const section = (label: string) =>
      el
        .querySelector(`nav button[aria-label="${label}"]`)
        ?.closest('[data-rail-section]')
        ?.getAttribute('data-rail-section');
    expect([section('PyMOL / VMD / ChimeraX console'), section('Export'), section('History')]).toEqual([
      'strip',
      'strip',
      'foot',
    ]);
  });

  it('is a rail tab named "PyMOL / VMD / ChimeraX console"; empty, one muted line and the examples (a press fills the field, nothing runs)', async () => {
    const { el, q, input, model, live } = await open();
    expect(
      el.querySelector(`[data-view-id="${ConsoleTabId}"], [aria-label="PyMOL / VMD / ChimeraX console"]`),
    ).toBeTruthy();
    expect(q('[data-console-empty]')?.textContent).toContain('Enter runs them as one step');
    const examples = [...el.querySelectorAll<HTMLButtonElement>('[data-console-empty] [role="listitem"] button')];
    expect(examples.map((b) => b.textContent)).toContain('as cartoon');
    // while empty, the live line says the keys
    expect(live()).toMatch(/^Enter runs · Shift\+Enter/);
    examples.find((b) => b.textContent === 'as cartoon')!.click();
    flush();
    expect(input.value).toBe('as cartoon');
    expect(model.entries.value).toEqual([]);
    // VMD swaps the examples and the placeholder
    const vmd = [...el.querySelectorAll<HTMLButtonElement>('[aria-label="Dialect"] button')].find(
      (b) => b.textContent === 'VMD',
    )!;
    vmd.click();
    flush();
    expect(input.placeholder).toMatch(/VMD/);
    const now = [...el.querySelectorAll('[data-console-empty] [role="listitem"] button')].map((b) => b.textContent);
    expect(now).toContain('mol addrep top');
  });

  it('Run and Clear greyed with their reasons', async () => {
    const { q, el } = await open();
    const run = el.querySelector<HTMLButtonElement>('button[aria-label="Run"]')!;
    const clear = el.querySelector<HTMLButtonElement>('button[aria-label="Clear"]')!;
    expect(run.getAttribute('aria-disabled') ?? String(run.disabled)).toMatch(/true/);
    expect(run.getAttribute('data-tip')).toBe('Type a command first');
    expect(clear.getAttribute('data-tip')).toBe('Nothing to clear');
    expect(q('[data-console-output]')).toBeTruthy();
  });

  it('the live line says what Enter will do; Enter runs as one step, the transcript says it, no toast', async () => {
    const { type, key, live, model, settle, el, viewer, plugin } = await open();
    type('color red, chain A');
    expect(live()).toMatch(/^Enter will color/);
    const steps = plugin.models.history.steps.value.length;
    const said = viewer.status.current.value;
    key('Enter');
    await settle();
    expect(model.entries.value.map((e) => [e.input, e.state])).toEqual([['color red, chain A', 'done']]);
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    const entry = el.querySelector('[data-console-entry]')!;
    expect(entry.textContent).toContain('PyMOL');
    expect(entry.textContent).toContain('Colored');
    // a console run is quiet: the status line posts nothing for it
    expect(viewer.status.current.value).toBe(said);
    // Clear is live now
    expect(el.querySelector('button[aria-label="Clear"]')!.getAttribute('data-tip')).toBe('Clear the output');
  });

  it('a lone undo that cannot run is said once: by its entry, not the status line (ui’s commands §4.10)', async () => {
    const { model, settle, viewer } = await open();
    const said: string[] = [];
    const sub = viewer.status.current.subscribe((m) => m && said.push(m.text));
    said.length = 0;
    // the load is the only step: undone, there is nothing more to undo
    for (let i = 0; i < 2; i++) {
      await model.submit('undo');
      await settle();
    }
    sub.unsubscribe();
    expect(model.entries.value.map((e) => e.state)).toEqual(['done', 'failed']);
    expect(model.entries.value.at(-1)!.lines.filter((l) => l.kind === 'error')).toHaveLength(1);
    expect(said).toEqual([]);
  });

  it('Enter on a line that does not read keeps the line and runs nothing; the live line says why', async () => {
    const { type, key, live, model, input } = await open();
    type('shwo sticks');
    expect(live()).toMatch(/shwo/);
    key('Enter');
    await Promise.resolve();
    expect(model.entries.value).toEqual([]);
    expect(input.value).toBe('shwo sticks');
  });

  it('a script with several errors says them all before anything runs; a runtime failure names its line', async () => {
    const { model, settle } = await open();
    model.addFiles([{ name: 'bad.pml', bytes: new TextEncoder().encode('shwo cartoon\ncolor nocolor, chain A\n') }]);
    await model.submit('');
    await settle();
    const [bad] = model.entries.value;
    expect(bad.state).toBe('failed');
    expect(bad.lines.filter((l) => l.kind === 'error')).toHaveLength(2);
    await model.submit('show sticks, resn REA\ncolor blue, resn ZZZ');
    await settle();
    const failed = model.entries.value.at(-1)!;
    expect(failed.state).toBe('failed');
    expect(failed.lines.at(-1)!.text).toMatch(/line 2.*1 line before it was undone|line 2[\s\S]*undone/);
  });

  it('the card: the usage of the command typed, then the options; Esc closes it; ↑ ↓ walk it, Tab takes one', async () => {
    const { type, key, q, el, input } = await open();
    type('color ');
    const card = q('[data-console-card]');
    expect(card).toBeTruthy();
    expect(q('[data-console-usage]')!.textContent).toMatch(/^color color, \[selection\]/);
    const options = [...el.querySelectorAll('[data-console-card] [role="option"]')];
    expect(options.length).toBeGreaterThan(1);
    // a color's swatch trails its kind
    expect(el.querySelector('[data-console-card] [role="option"] span span')).toBeTruthy();
    key('ArrowDown');
    expect(input.getAttribute('aria-activedescendant')).toMatch(/-0$/);
    key('Tab');
    expect(input.value.length).toBeGreaterThan('color '.length);
    type('color ');
    key('Escape');
    expect(q('[data-console-card]')).toBeNull();
  });

  it('Mod+I lists every command on the empty field', async () => {
    const { key, el } = await open();
    key('i', { ctrlKey: true });
    const options = el.querySelectorAll('[data-console-card] [role="option"]');
    expect(options.length).toBeGreaterThan(20);
  });

  it('history: ↑ ↓ walk the lines run, while no card is open; Shift+Enter is a new line', async () => {
    const { type, key, input, settle } = await open();
    type('hide everything, resn HOH');
    key('Enter');
    await settle();
    type('');
    key('ArrowUp');
    expect(input.value).toBe('hide everything, resn HOH');
    key('ArrowDown');
    expect(input.value).toBe('');
    type('as cartoon');
    key('Enter', { shiftKey: true });
    // the newline is the field's own: Enter with Shift is not prevented
    expect(input.value).toBe('as cartoon');
    type('as cartoon\nshow sticks, resn REA\n\n\n\n\n\n\n\n');
    expect(input.rows).toBe(8);
    type('as cartoon');
    expect(input.rows).toBe(2);
  });

  it('a script opened from Open files is a chip in the composer until Enter (EC-289); Edit puts a line back', async () => {
    const { plugin, el, model, settle, live, input } = await open();
    const pml = { name: 'style.pml', bytes: Uint8Array.from(new TextEncoder().encode('as cartoon\n')) };
    const r = await plugin.commands.run('data.load-files', { files: [pml] }, { origin: 'person' });
    expect(r.ok, r.message).toBe(true);
    await settle();
    expect(
      model.files.value.map((f) => f.name),
      JSON.stringify(r),
    ).toEqual(['style.pml']);
    expect([...el.querySelectorAll('[data-console-chip]')].map((c) => c.textContent)).toEqual(['style.pml']);
    expect(model.entries.value).toEqual([]);
    expect(live()).toMatch(/Enter will run style\.pml/);
    await model.submit('');
    await settle();
    expect(el.querySelectorAll('[data-console-chip]')).toHaveLength(0);
    expect(model.entries.value.map((e) => [e.input, e.state])).toEqual([['style.pml', 'done']]);
    // a typed line's Edit puts it back; a script's has none
    await model.submit('color red, chain A');
    await settle();
    const edits = el.querySelectorAll<HTMLButtonElement>(
      '[data-console-entry] button[aria-label="Edit and run again"], [data-console-entry] button[data-tip="Edit and run again"]',
    );
    expect(edits).toHaveLength(1);
    edits[0].click();
    flush();
    expect(input.value).toBe('color red, chain A');
  });

  it('narrow: the compact bar holds no console button; More lists it and opens it', async () => {
    const { el, viewer } = await open({ load: false });
    viewer.shell.setWidth(390);
    await tick();
    expect(viewer.shell.mode.value).toBe('compact');
    const bar = el.querySelector<HTMLElement>('[role="tablist"][aria-label="Views"]')!;
    expect([...bar.querySelectorAll('button')].map((b) => b.textContent)).not.toContain(
      'PyMOL / VMD / ChimeraX console',
    );
    const more = [...el.querySelectorAll<HTMLButtonElement>('button[aria-haspopup="menu"]')].find(
      (b) => b.parentElement === bar.parentElement,
    )!;
    more.click();
    flush();
    const item = [...document.querySelectorAll<HTMLElement>('[role="menuitem"]')].find((i) =>
      i.textContent?.includes('PyMOL / VMD / ChimeraX console'),
    )!;
    expect(item).toBeTruthy();
    item.click();
    await tick();
    expect(el.querySelector('[data-console-input]')).toBeTruthy();
  });

  it('compact: the composer and the last entry', async () => {
    const { model, settle, el, viewer } = await open();
    await model.submit('color red, chain A');
    await model.submit('color blue, chain A');
    await settle();
    expect(el.querySelectorAll('[data-console-entry]')).toHaveLength(2);
    viewer.shell.setWidth(390);
    await tick();
    expect(viewer.shell.mode.value).toBe('compact');
    await viewer.run('view.open', { view: ConsoleTabId });
    await tick();
    expect(el.querySelectorAll('[data-console-entry]')).toHaveLength(1);
    expect(el.querySelector('[data-console-entry]')!.textContent).toContain('color blue');
  });

  it("past maxEntries the oldest go and the transcript says how many; a run's end copies no transcript", async () => {
    const { model: made } = await open();
    const model = new ConsoleModel({ ...made.options, maxEntries: 3 });
    let sets = 0;
    const sub = model.entries.subscribe(() => void sets++);
    const host = document.createElement('div');
    document.body.append(host);
    const dispose = render(() => <ConsoleView model={model} />, host);
    try {
      sets = 0;
      for (let i = 1; i <= 5; i++) await model.submit(`color red, chain A\n# ${i}`);
      await tick();
      // one set a submission (its entry pushed); its end set the entry's own result
      expect(sets).toBe(5);
      expect(model.entries.value).toHaveLength(3);
      expect(model.entries.value.map((e) => e.input.split('# ')[1])).toEqual(['3', '4', '5']);
      expect(model.entries.value.every((e) => e.state === 'done')).toBe(true);
      expect(model.dropped.value).toBe(2);
      expect(host.querySelector('[data-console-dropped]')?.textContent).toContain('2 earlier entries cleared');
      expect(host.querySelectorAll('[data-console-entry][data-state="done"]')).toHaveLength(3);
      model.clear();
      flush();
      expect(model.dropped.value).toBe(0);
      expect(host.querySelector('[data-console-dropped]')).toBeNull();
    } finally {
      sub.unsubscribe();
      dispose();
      host.remove();
    }
  });
});
