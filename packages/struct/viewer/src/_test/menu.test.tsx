// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { Icon } from '@molstar/ui/components/icon/icon';
import { flush, flushFrame, render } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { StructViewer } from '../index.js';
import { CommandMenuModel } from '../views/menu/menu-model.js';
import { LoadOnce } from '@molstar/ui/load-once';
import { CommandMenuCode, CommandMenuLayer, loadCommandMenu } from '../views/menu/menu-view.js';
import { defaultPlugin, key, load1cbs, microtasks, mountViewer } from './fixture.js';

// The command menu in the viewer (viewer › Command menu): over the stage wherever opened, the rail's corner item and
// mod+K, groups and search, the sentence with the target's completions, Open in (⌥↵), a command alone (EC-7), nothing
// loaded (EC-6), a failed run kept (EC-8), a target in two structures.

let plugin: StructPlugin;
let viewer: StructViewer;
let el: HTMLElement;
let close: () => Promise<void>;
beforeAll(async () => {
  // the menu's view is a chunk loaded at the first open: loaded here once, so a test's open draws at once
  await loadCommandMenu();
  plugin = await defaultPlugin();
  ({ viewer, el, close } = await mountViewer(plugin));
});
afterAll(async () => {
  await close();
  await plugin.dispose();
});
afterEach(() => {
  viewer.menu.close();
  flush();
});

const dialog = () => el.querySelector<HTMLElement>('[role="dialog"][aria-label="Commands"]');
const input = () => dialog()!.querySelector<HTMLInputElement>('input[role=combobox]')!;
const rows = () => [...dialog()!.querySelectorAll<HTMLElement>('[role=option]')];
const row = (title: string) => rows().find((r) => r.textContent?.includes(title));
const type = (text: string) => {
  input().value = text;
  input().dispatchEvent(new Event('input', { bubbles: true }));
  flushFrame();
  flush();
};
const corner = () => el.querySelector<HTMLElement>('button[aria-label="Search commands"]')!;

describe('opening (F-CMD-1)', () => {
  it("the rail's corner item runs view.open-commands: it opens over the stage, centred; again closes it", async () => {
    const ran: string[] = [];
    const sub = plugin.commands.outcomes.subscribe((o) => void ran.push(o.command.id));
    corner().click();
    await microtasks();
    expect(ran).toContain('view.open-commands');
    const d = dialog();
    expect(d).toBeTruthy();
    // in the stage's overlays: centred over the stage, not anchored to its button
    expect(d!.closest('[data-msui-stage]')).toBeTruthy();
    // centred on the stage's own rect (`centreOn`, placement tested in ui), not anchored to its button
    expect(d!.parentElement!.getAttribute('data-placement')).toBe('within');
    corner().click();
    await microtasks();
    expect(dialog()).toBeNull();
    sub.unsubscribe();
  });

  it('a key the plugin takes never reaches the browser (mod+K prevented); mod+K again closes the open menu', async () => {
    const e = key(viewer.root, 'k', { ctrlKey: true });
    expect(e.defaultPrevented).toBe(true);
    await microtasks();
    expect(dialog()).toBeTruthy();
    const again = key(input(), 'k', { ctrlKey: true });
    expect(again.defaultPrevented).toBe(true);
    expect(dialog()).toBeNull();
  });

  it("the shared field rule (ui's `fieldKeepsChord`, commands §6.1): mod+Shift+V and a non-Latin layout's mod+V stay the field's; an image input keeps none", () => {
    const field = document.createElement('input');
    const image = document.createElement('input');
    image.type = 'image';
    viewer.root.append(field, image);
    const handled = vi.spyOn(plugin.commands, 'handleKey');
    try {
      // paste as plain text (GATE 2, question 3)
      expect(key(field, 'V', { ctrlKey: true, shiftKey: true }).defaultPrevented).toBe(false);
      // a Cyrillic layout's V key: its letter by `code`
      expect(key(field, 'м', { ctrlKey: true, code: 'KeyV' }).defaultPrevented).toBe(false);
      expect(handled).not.toHaveBeenCalled();
      // an image input edits no text: mod+Z is the plugin's
      key(image, 'z', { ctrlKey: true });
      expect(handled).toHaveBeenCalledTimes(1);
    } finally {
      handled.mockRestore();
      field.remove();
      image.remove();
      viewer.menu.close();
    }
  });

  it("a text field's own chords stay the field's: mod+Z in an input runs nothing on the scene", () => {
    const field = document.createElement('input');
    viewer.root.append(field);
    const handled = vi.spyOn(plugin.commands, 'handleKey');
    try {
      const z = key(field, 'z', { ctrlKey: true });
      expect(z.defaultPrevented).toBe(false);
      expect(handled).not.toHaveBeenCalled();
      // not a field chord: given to the plugin
      key(field, 'k', { ctrlKey: true });
      expect(handled).toHaveBeenCalledTimes(1);
    } finally {
      handled.mockRestore();
      field.remove();
      viewer.menu.close();
    }
  });

  it('mod+K on the viewer opens it (view.open-commands); Escape closes it', async () => {
    key(viewer.root, 'k', { ctrlKey: true });
    await microtasks();
    expect(dialog()).toBeTruthy();
    key(input(), 'Escape');
    expect(dialog()).toBeNull();
  });
});

describe('nothing loaded (EC-6)', () => {
  it('structure commands are listed greyed, "Nothing is loaded."; picking one says why above the list', () => {
    viewer.menu.open();
    flush();
    type('show as');
    const show = row('Show as')!;
    expect(show.getAttribute('aria-disabled')).toBe('true');
    expect(show.textContent).toContain('Nothing is loaded.');
    show.click();
    flush();
    expect(dialog()!.querySelector('[role=alert]')?.textContent).toContain('Nothing is loaded.');
    // a load is not a structure command
    type('load');
    expect(rows().some((r) => r.getAttribute('aria-disabled') !== 'true')).toBe(true);
  });

  it('loading first: the loads suggested by their priority, before Recent and the groups (plugin › Commands)', () => {
    viewer.menu.open();
    flush();
    const captions = [...dialog()!.querySelectorAll('[role=presentation]')].map((c) => c.textContent);
    expect(captions[0]).toBe('Suggested');
    const titles = rows()
      .slice(0, 4)
      .map((r) => r.querySelector('[data-row-title], .msui-command-menu-rowTitle')?.textContent ?? r.textContent);
    expect(titles.map((t) => t?.split(/(?=[A-Z][a-z]+ [a-z])/)[0])).toEqual([
      expect.stringContaining('Load structure'),
      expect.stringContaining('Open files'),
      expect.stringContaining('Load file'),
      expect.stringContaining('Load density'),
    ]);
    // each says what it loads
    expect(rows()[0]!.textContent).toContain('From PDB');
  });

  it('aliases: "fetch", "load" and "open" find Load structure; "fetch 1cbs" starts it', () => {
    viewer.menu.open();
    flush();
    for (const word of ['fetch', 'load', 'open']) {
      type(word);
      expect(row('Load structure'), word).toBeTruthy();
    }
    type('fetch 1cbs');
    expect(rows()[0]!.textContent).toContain('Load structure');
  });

  it("an entry's id is its first row, Enter its load; words are commands (plugin › Loading › Entries)", async () => {
    viewer.menu.open();
    flush();
    type('1jj2');
    expect(rows()[0]!.textContent).toBe('Load 1JJ2 from PDB');
    type('move');
    expect(rows().some((r) => r.textContent?.startsWith('Load MOVE'))).toBe(false);
    type('AF-P69905-F1');
    expect(rows()[0]!.textContent).toBe('Load AF-P69905-F1 from AlphaFold DB');
    const press = vi.spyOn(plugin.commands, 'press').mockImplementation(() => {});
    key(input(), 'Enter');
    await microtasks();
    expect(press.mock.calls).toEqual([['data.load-entry', { source: 'afdb', ids: 'AF-P69905-F1' }]]);
    press.mockRestore();
    expect(dialog()).toBeNull();
  });

  it('Suggested follows a load while the menu is open (the context tracks the scene)', async () => {
    viewer.menu.open();
    flush();
    expect(dialog()!.querySelector('[role=presentation]')?.textContent).toBe('Suggested');
    // the context is what the rows derive from: a new one as the scene's roots change
    const before = plugin.commands.context.value;
    await load1cbs(plugin);
    expect(plugin.commands.context.value).not.toBe(before);
    flushFrame();
    flush();
    expect([...dialog()!.querySelectorAll('[role=presentation]')].map((c) => c.textContent)).not.toContain('Suggested');
    viewer.menu.close();
    await plugin.commands.run('session.clear', { confirm: true });
    await plugin.settle();
  });

  it('the menu key on the page works after a run removed what opened the menu', async () => {
    const opener = document.createElement('button');
    viewer.root.append(opener);
    opener.focus();
    viewer.menu.open();
    flush();
    await microtasks();
    opener.remove();
    viewer.menu.close();
    flush();
    await microtasks();
    // the focus is the viewer's (its root), so its keys reach it
    expect(viewer.root.contains(document.activeElement)).toBe(true);
    const e = key(document.activeElement as HTMLElement, 'k', { ctrlKey: true });
    expect(e.defaultPrevented).toBe(true);
    await microtasks();
    expect(dialog()).toBeTruthy();
  });

  it('Load structure: its source and ID inline, each chip named; the rest under Options', () => {
    viewer.menu.open({ command: 'data.load-entry' });
    flush();
    const inv = viewer.menu.commands.active.value!;
    expect(inv.state.value.fields.map((f) => f.id)).toEqual(['source', 'ids']);
    expect(inv.state.value.formOnly).toEqual(expect.arrayContaining(['provider', 'label', 'preset', 'visuals']));
    const source = dialog()!.querySelector<HTMLElement>('[data-field="source"]')!;
    expect(source.textContent).toBe('SourcePDB');
    expect(dialog()!.textContent).toContain('Options');
    // the source's example, shown and sent, and typed over: the caret is there
    const example = inv.args().ids;
    expect(example).toMatch(/\w/);
    expect(inv.state.value).toMatchObject({ field: 'ids', missing: [] });
    inv.set('source', 'swissmodel');
    expect(inv.args().ids).not.toBe(example);
    inv.set('ids', 'P12345');
    expect(inv.args()).toMatchObject({ source: 'swissmodel', ids: 'P12345' });
  });
});

describe('with a structure (F-CMD-3, F-CMD-8)', () => {
  beforeAll(async () => {
    await load1cbs(plugin);
  });
  // nothing loaded again for the tests that need it (a shuffled order runs them after these)
  afterAll(async () => {
    await plugin.commands.run('session.clear', { confirm: true });
    await plugin.settle();
  });

  it("a search finds commands at any depth; the Select group (EC-10's rows) with its shared mode as toggles", () => {
    viewer.menu.open();
    flush();
    type('focus');
    expect(row('Focus')).toBeTruthy();
    viewer.menu.open({ group: 'select' });
    flush();
    expect(input().getAttribute('placeholder')).toBe('Search in Select');
    // By chain has one command for 1CBS's one chain (under the minimum of three): its row lists in Select
    expect(row('By entity')).toBeTruthy();
    expect(row('Select')).toBeTruthy();
    const mode = [...dialog()!.querySelectorAll<HTMLElement>('button[aria-pressed]')];
    expect(mode.map((b) => b.textContent)).toEqual(['Replace', 'Add', 'Subtract', 'Intersect']);
    mode[1]!.click();
    flush();
    expect(viewer.menu.commands.sharedValue('select')).toBe('add');
    mode[0]!.click();
    flush();
  });

  it('Recent: a command run from the menu is listed first when it opens again', async () => {
    viewer.menu.open();
    flush();
    type('reset layout');
    key(input(), 'Enter');
    await microtasks();
    expect(dialog()).toBeNull();
    viewer.menu.open();
    flush();
    const caption = [...dialog()!.querySelectorAll('[role=presentation]')].map((c) => c.textContent);
    expect(caption[0]).toBe('Recent');
    expect(rows()[0]!.textContent).toContain('Reset');
  });

  it("the command menu draws the `command` icon everywhere it is drawn: the rail's corner, its own row, Home's footer", async () => {
    // a glyph's markup, as drawn (`Icon` clones one template a name)
    const drawn = (host: Element | null | undefined) => host?.querySelector('svg')?.innerHTML;
    const command = Icon({ name: 'command' }).innerHTML;
    expect(Icon({ name: 'search' }).innerHTML).not.toBe(command);
    expect(plugin.commands.get('view.open-commands')!.icon).toBe('command');
    expect(drawn(corner())).toBe(command);
    // the keys' list (`?`): the command's own row
    viewer.menu.open({ initial: '?' });
    flush();
    expect(drawn(row('Search commands'))).toBe(command);
    viewer.menu.close();
    flush();
    // Home's footer
    await viewer.run('view.open', { view: 'home' });
    flush();
    const footer = [...el.querySelectorAll<HTMLElement>('button')].find((b) =>
      b.textContent?.includes('Search every command'),
    );
    expect(drawn(footer)).toBe(command);
  });

  it('prefixes: ? lists the prefixes and every command with a key', () => {
    viewer.menu.open({ initial: '?' });
    flush();
    expect(row('Search commands')).toBeTruthy();
  });

  it('a group the plugin does not show opens at the top', () => {
    viewer.menu.open({ group: 'no-such-group' });
    flush();
    expect(input().getAttribute('placeholder')).toBe('Search commands, or type ? for help');
  });

  it('EC-5: the target field completes from the reader; an example fills the field for editing', () => {
    viewer.menu.open({ command: 'focus.set' });
    flush();
    type('lig');
    expect(row('ligand')).toBeTruthy();
    type('');
    row('A:12-40')!.click();
    flush();
    expect(input().value).toBe('A:12-40');
  });

  it("EC-5: a query's language is the field's second control, only while the text is a query; picked, it reads by it", () => {
    viewer.menu.open({ command: 'focus.set' });
    flush();
    type('ligand');
    const field = () => dialog()!.querySelector<HTMLButtonElement>('button[aria-label="Language"]');
    expect(field()).toBeNull();
    type('resn REA');
    // a language picked once per query: a select (ui styles §5, when a strip fits)
    expect(dialog()!.querySelector('[role=radiogroup]')).toBeNull();
    expect(field()!.textContent).toContain('PyMOL');
    field()!.click();
    flush();
    const vmd = [...document.querySelectorAll<HTMLElement>('[role=option]')].find((b) => b.textContent === 'VMD')!;
    vmd.click();
    flush();
    expect(viewer.menu.commands.active.value!.control.value?.value).toBe('vmd');
  });

  it('EC-5: a query explained (its language, what it selects); one that matches nothing is not-found, a warning', () => {
    viewer.menu.open({ command: 'focus.set' });
    flush();
    type('resn REA');
    key(input(), 'ArrowDown');
    expect(dialog()!.textContent).toContain('Read as a PyMOL query: resn REA');
    expect(dialog()!.textContent).toMatch(/Selects 1 residue · \d+ atoms in 1CBS/);
    type('chain Z');
    key(input(), 'Enter');
    const line = dialog()!.querySelector('[role=alert]')!;
    expect(line.textContent).toContain('Nothing matches “chain Z”');
    expect(line.getAttribute('data-tone')).toBe('warning');
  });

  it('EC-1: Show as draws its type strip (the sentence lists none for it); a pick sets the type', () => {
    viewer.menu.open({ command: 'representation.set', values: { target: 'ligand' } });
    flush();
    const inv = viewer.menu.commands.active.value!;
    inv.focus('type');
    flush();
    const strip = [...dialog()!.querySelectorAll<HTMLElement>('[role=radiogroup]')].find((g) =>
      g.textContent?.includes('Spacefill'),
    )!;
    expect(strip).toBeTruthy();
    expect(dialog()!.querySelectorAll('[role=listbox] [role=option]').length).toBe(0);
    [...strip.querySelectorAll<HTMLElement>('[role=radio]')].find((b) => b.textContent === 'Spacefill')!.click();
    flush();
    expect(inv.state.value.values.type).toBe('spacefill');
  });

  it("EC-2, v5's fidelity: the type's and the theme's every param are in the Options fold", () => {
    viewer.menu.open({ command: 'representation.set', values: { target: 'ligand', type: 'cartoon' } });
    flush();
    let inv = viewer.menu.commands.active.value!;
    expect(inv.state.value.formOnly).toContain('params');
    const typeParams = Object.keys((inv.params.params as { params: object }).params);
    expect(typeParams).toEqual(expect.arrayContaining(['sizeFactor', 'alpha', 'quality']));
    expect(dialog()!.textContent).toContain('Options');
    // opened while the menu shows another command: that one goes, this one opens
    viewer.menu.open({ command: 'representation.color-by', values: { target: 'polymer', theme: 'chain-id' } });
    flush();
    inv = viewer.menu.commands.active.value!;
    expect(Object.keys((inv.params.params as { params: object }).params)).toContain('palette');
    // Color by's own form: the themes by category
    expect(dialog()!.textContent).toContain('Chain Id');
  });

  it('a failed run keeps the sentence open with its values and its error (EC-8)', async () => {
    viewer.menu.open({ command: 'representation.set', values: { target: 'ligand', type: 'no-such-type' } });
    flush();
    key(input(), 'Enter');
    await microtasks();
    await plugin.settle();
    flush();
    expect(dialog()).toBeTruthy();
    expect(dialog()!.querySelector('[role=alert]')?.textContent).toContain("No representation type 'no-such-type'");
    expect(dialog()!.textContent).toContain('no-such-type');
  });

  it('a host opens it on one command, its values set; Esc closes it, no list to go back to (EC-7)', () => {
    expect(viewer.menu.open({ command: 'focus.set', values: { target: 'ligand' } })).toEqual({ ok: true });
    flush();
    expect(dialog()!.textContent).toContain('Focus');
    expect(dialog()!.textContent).toContain('ligand');
    expect(dialog()!.textContent).toContain('esc close');
    key(input(), 'Escape');
    expect(dialog()).toBeNull();
  });

  it('Open where it lives (⌥↵, F-CMD-6): the menu closes and the place the spec names opens', async () => {
    const opened: (string | undefined)[][] = [];
    const model = new CommandMenuModel(
      plugin,
      { places: { 'representation.set': { view: 'scene', section: 'looks', title: 'Scene › Looks' } } },
      (view, section) => opened.push([view, section]),
    );
    const host = document.createElement('div');
    host.style.position = 'relative';
    document.body.append(host);
    const dispose = render(() => <CommandMenuLayer model={model} />, host);
    try {
      model.open({ command: 'representation.set' });
      flush();
      const menu = host.querySelector<HTMLElement>('[role=dialog]')!;
      expect(menu.textContent).toContain('open Scene › Looks');
      key(menu.querySelector('input[role=combobox]')!, 'Enter', { altKey: true });
      expect(host.querySelector('[role=dialog]')).toBeNull();
      expect(opened).toEqual([['scene', 'looks']]);
    } finally {
      dispose();
      model.dispose();
      host.remove();
    }
  });

  it('opened while a field has the focus and its view still loading: what is typed lands in the menu, not the field', async () => {
    const model = new CommandMenuModel(plugin);
    const host = document.createElement('div');
    const field = document.createElement('textarea');
    document.body.append(field, host);
    let done!: () => void;
    const gate = new Promise<void>((r) => (done = r));
    const dispose = render(
      () => <CommandMenuLayer model={model} view={new LoadOnce(() => gate.then(loadCommandMenu))} />,
      host,
    );
    try {
      field.focus();
      // a press on a button that takes no focus (Safari's): the field keeps it as the menu opens
      model.toggle();
      flush();
      await microtasks();
      const typing = document.activeElement as HTMLInputElement;
      expect(typing).not.toBe(field);
      typing.value = 'col';
      typing.dispatchEvent(new Event('input', { bubbles: true }));
      done();
      await microtasks();
      flush();
      await microtasks();
      const menuInput = host.querySelector<HTMLInputElement>('[role=dialog] input[role=combobox]')!;
      expect(field.value).toBe('');
      expect(menuInput.value).toBe('col');
      expect(document.activeElement).toBe(menuInput);
      // closing gives the focus back to the field
      key(menuInput, 'Escape');
      expect(document.activeElement).toBe(field);
    } finally {
      dispose();
      model.dispose();
      host.remove();
      field.remove();
    }
  });

  it("a structure field takes a loaded structure by its name, its choices the loaded ones (Density streaming's)", () => {
    viewer.menu.open({ command: 'volume.set-streaming' });
    flush();
    const inv = viewer.menu.commands.active.value!;
    // the one loaded structure is its start, read by its name
    const ref = plugin.models.scene.roots.value[0]!.id;
    expect(inv.state.value.values.structure).toBe(ref);
    expect(dialog()!.querySelector<HTMLElement>('[data-field="structure"]')!.textContent).toBe('Structure1CBS');
    inv.focus('structure');
    inv.set('structure', undefined);
    flush();
    // the loaded ones are its choices, by name
    expect(rows().map((r) => r.textContent)).toEqual([expect.stringContaining('1CBS')]);
    // a name that is not loaded: not found, naming what is (Enter reads it and runs nothing)
    type('1tqn');
    key(input(), 'Enter');
    flush();
    expect(dialog()!.textContent).toContain('No structure “1tqn”');
    expect(dialog()!.textContent).toContain('Loaded: #1 1CBS.');
    type('1cbs');
    key(input(), 'Tab');
    flush();
    expect(inv.state.value.values.structure).toBe(ref);
    expect(dialog()!.querySelector<HTMLElement>('[data-field="structure"]')!.textContent).toBe('Structure1CBS');
  });

  it("a host's run names a structure: resolved to its ref before the run; one not loaded is not-found", async () => {
    const r = await plugin.commands.run('structure.reset-transform', { structure: '1cbs' });
    expect(r).toMatchObject({ ok: true });
    const missing = await plugin.commands.run('structure.reset-transform', { structure: '1tqn' });
    expect(missing).toMatchObject({ ok: false, code: 'not-found', field: 'structure' });
  });

  it('a structure removed between the choice and the run is said by its name, not its ref', async () => {
    viewer.menu.open({ command: 'volume.set-streaming' });
    flush();
    const ref = plugin.models.scene.roots.value[0]!.id;
    expect(viewer.menu.commands.active.value!.state.value.values.structure).toBe(ref);
    await plugin.commands.run('structure.remove', { structure: ref });
    await plugin.settle();
    flush();
    key(input(), 'Enter');
    await microtasks();
    flush();
    expect(dialog()!.textContent).toContain('No structure “1CBS”');
    expect(dialog()!.textContent).not.toContain(ref);
    viewer.menu.close();
    await load1cbs(plugin);
  });

  describe('two structures', () => {
    beforeAll(async () => {
      await loadCopy(plugin);
    });
    afterAll(async () => {
      await plugin.commands.run('session.clear', { confirm: true });
      await load1cbs(plugin);
    });

    it('EC-5: a target in both is one completion row per structure, each the target in that one', async () => {
      viewer.menu.open({ command: 'focus.set' });
      flush();
      type('ligand');
      const each = rows().filter((r) => r.textContent?.includes('· ligand'));
      expect(each.map((r) => r.textContent?.split('·')[0]?.trim())).toEqual(['1CBS', '1CBS (2)']);
      each[1]!.click();
      flush();
      const value = viewer.menu.commands.active.value?.state.value.values.target as string;
      expect(value).toMatch(/^@\S+: ligand$/);
      expect(plugin.targets.read(value).structures).toHaveLength(1);
    });

    it('run as typed, a command meant for one structure fails on its field naming them', async () => {
      // focus focuses each (EC-72): a measurement's label is in one structure
      viewer.menu.open({ command: 'measurement.add-label', values: { target: 'ligand' } });
      flush();
      key(input(), 'Enter');
      await microtasks();
      flush();
      const alert = dialog()!.querySelector('[role=alert]')?.textContent ?? '';
      expect(alert).toContain('2 structures');
      expect(viewer.menu.commands.active.value?.state.value.field).toBe('target');
    });
  });
});

/** A second 1CBS (a copy): a target resolves in both. */
async function loadCopy(p: StructPlugin) {
  const cif = readFileSync(resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif'), 'utf8');
  const r = await p.api.data.loadData({ data: cif, format: 'mmcif', copy: true }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await p.settle();
  expect(p.models.scene.roots.value.length).toBe(2);
}

describe('its code did not load', () => {
  it('says so where the answers are, with a Retry that opens it as it was asked for', async () => {
    await close();
    const code = await loadCommandMenu();
    let fail!: (e: Error) => void;
    CommandMenuCode.reset(new Promise((_, reject) => (fail = reject)));
    ({ viewer, el, close } = await mountViewer(plugin));
    const run = viewer.run('view.open-commands', { group: 'select' });
    await microtasks();
    fail(new Error('offline'));
    expect(await run).toMatchObject({
      ok: false,
      message: 'The command menu could not load',
      detail: { code: 'struct.viewer.menu-failed' },
    });
    await microtasks();
    expect(dialog()).toBeNull();
    const said = viewer.status.current.value!;
    expect([said.text, said.kind]).toEqual(['The command menu could not load', 'error']);
    const retry = said.actions!.find((a) => 'label' in a && a.label === 'Retry') as { run(): void };
    CommandMenuCode.reset(Promise.resolve(code));
    retry.run();
    await microtasks();
    flush();
    expect(dialog()).toBeTruthy();
    expect(viewer.menu.opened.value).toMatchObject({ group: 'select' });
  });
});
