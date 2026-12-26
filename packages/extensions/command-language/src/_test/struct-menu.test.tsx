// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import type { StructPlugin } from '@molstar/struct-plugin';
import { createStructMenu } from '@molstar/struct-plugin/commands/menu';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { createStructViewer, DefaultStructViewerSpec, type StructViewer } from '@molstar/struct-viewer';
import { loadCommandMenu } from '@molstar/struct-viewer/testing';
import { flush, flushFrame } from '@molstar/ui/dom';
import { afterEach, describe, expect, it } from 'vitest';
import { CommandLanguage } from '../struct-plugin.js';
import { CommandLanguageViews } from '../struct-viewer.js';
import { commandLanguageModels } from '../struct/plugin.js';

// The command menu's prefixes (_spec §11.3; plugin › Commands › Menu, palette prefixes; plugin › Extensions › Lazy):
// `pymol `, `vmd ` and `!` listed from the stub before the extension loads (typing one loads it), each line's rows its
// parse: what it will do, or an error row that keeps the menu open; `!` with no default dialect offers both; `?` lists
// the prefixes. A run from the menu is the person's, never in the Console's transcript.

const cif = readFileSync(resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif'), 'utf8');

let made: { plugin: StructPlugin; viewer: StructViewer; el: HTMLElement }[] = [];
afterEach(async () => {
  for (const m of made) {
    m.viewer.menu.close();
    await m.viewer.dispose();
    await m.plugin.dispose();
    m.el.remove();
  }
  made = [];
});

const turn = async () => {
  await new Promise((r) => setTimeout(r, 0));
  flush();
};

async function setup() {
  await loadCommandMenu();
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
  const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
  expect(r.ok).toBe(true);
  await plugin.settle();
  const dialog = () => el.querySelector<HTMLElement>('[role="dialog"][aria-label="Commands"]');
  const input = () => dialog()!.querySelector<HTMLInputElement>('input[role=combobox]')!;
  const rows = () => [...dialog()!.querySelectorAll<HTMLElement>('[role=option]')].map((o) => o.textContent ?? '');
  const option = (text: string) =>
    [...dialog()!.querySelectorAll<HTMLElement>('[role=option]')].find((o) => o.textContent?.includes(text));
  const type = (text: string) => {
    input().value = text;
    input().dispatchEvent(new Event('input', { bubbles: true }));
    flushFrame();
    flush();
  };
  const openMenu = async () => {
    el.querySelector<HTMLElement>('button[aria-label="Search commands"]')!.click();
    await turn();
    expect(dialog()).toBeTruthy();
  };
  return { plugin, viewer, el, dialog, input, rows, option, type, openMenu };
}

describe('the command menu: pymol, vmd and !', () => {
  it('lists the prefixes before the extension loads; typing one loads it, then its rows are the line read', async () => {
    const { plugin, openMenu, type, rows } = await setup();
    const state = () => plugin.extensions.list.value.find((e) => e.id === 'command-language')?.state;
    expect(state()).toBe('stub');
    const menu = createStructMenu(plugin);
    expect(menu.prefixes.map((p) => p.char)).toEqual(expect.arrayContaining(['pymol ', 'vmd ', '!']));
    menu.dispose();
    await openMenu();
    type('pymol show sticks, resn REA');
    expect(rows()[0]).toMatch(/Loading PyMOL, VMD and ChimeraX commands/);
    await plugin.extensions.load('command-language');
    await turn();
    // the loaded part's rows replace "Loading…" as it lands, no keystroke: the line's parse, what Enter will do
    expect(state()).toBe('loaded');
    expect(rows()[0]).toMatch(/Show 'resn REA' as sticks/);
  });

  it('a line that does not read is an error row that keeps the menu open; Enter on the run row runs it as one step', async () => {
    const { plugin, openMenu, type, rows, option, dialog } = await setup();
    await plugin.extensions.load('command-language');
    await openMenu();
    type('pymol shwo sticks');
    const error = option('shwo');
    expect(error).toBeTruthy();
    error!.click();
    await turn();
    expect(dialog()).toBeTruthy();
    const steps = plugin.models.history.steps.value.length;
    type('vmd mol modcolor 0 top ColorID 1');
    expect(rows()[0]).toBeTruthy();
    type('pymol color red, chain A');
    option('#ff0000')!.click();
    await plugin.settle();
    await turn();
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    // the menu's runs are not in the Console's transcript
    expect(commandLanguageModels(plugin.models)!.console.entries.value).toEqual([]);
  });

  it('! with no default dialect offers each; once chosen, the other dialects are its last rows', async () => {
    const { plugin, openMenu, type, rows, option } = await setup();
    await plugin.extensions.load('command-language');
    await openMenu();
    type('!');
    expect(rows()).toEqual([
      expect.stringContaining('Read ! as PyMOL'),
      expect.stringContaining('Read ! as VMD'),
      expect.stringContaining('Read ! as ChimeraX'),
    ]);
    option('Read ! as VMD')!.click();
    await turn();
    flushFrame();
    flush();
    expect(rows().at(-2)).toMatch(/Read ! as PyMOL instead of VMD/);
    expect(rows().at(-1)).toMatch(/Read ! as ChimeraX instead of VMD/);
    type('!mol addrep top');
    expect(rows()[0]).toMatch(/rep/i);
  });

  it('? lists the prefixes', async () => {
    const { plugin, openMenu, type, rows } = await setup();
    await plugin.extensions.load('command-language');
    await openMenu();
    type('?');
    const said = rows().join('\n');
    expect(said).toMatch(/pymol\s+PyMOL command/);
    expect(said).toMatch(/vmd\s+VMD command/);
    expect(said).toMatch(/!\s+Command in the default dialect/);
  });
});
