// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, expect, it } from 'vitest';
import { createStructPlugin, type StructPlugin } from '@molstar/struct-plugin';
import type { CatalogueArgument } from '@molstar/ui/commands/catalogue';
import { fixtureAssets, manualClock } from '@molstar/struct-plugin/testing';
import { standInCanvasHost } from '@molstar/struct-plugin/testing-canvas';
import { appPluginSpec } from '../compose.js';

// A part not loaded registers stubs (ui's commands §4.2.1): every command of the app is found before its part loads.

/**
 * The stubs that do not say what they take: picked, their part loads before they ask, and a catalogue says that they are
 * not loaded in place of their arguments. A part is taken out as its stubs get their `params` (Struct*'s TODO, Commands); none is added.
 */
const Untold = new Set([
  'assembly-symmetry',
  'script',
  'pae',
  'video',
  'debug-helpers',
  'pdbe',
  'rcsb',
  'wwpdb',
  'zenodo',
  'anvil',
  'dnatco',
  'sb-ncbr',
  'kinemage',
]);

type Stubbed = { readonly id: string; readonly stub?: { readonly commands?: readonly { readonly id: string }[] } };
const lazy = (appPluginSpec().extensions as readonly Stubbed[]).filter((e) => e.stub);

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await createStructPlugin(appPluginSpec(), {
    assets: fixtureAssets(),
    clock: manualClock(),
    canvas: standInCanvasHost(),
  });
});
afterAll(() => plugin.dispose());

const states = () => plugin.extensions.list.value.filter((e) => e.lazy).map((e) => e.state);

it('every command of a part not loaded is found by its title and in the catalogue, and nothing loads for it', () => {
  const ids = lazy.flatMap((e) => (e.stub!.commands ?? []).map((c) => c.id));
  expect(ids.length).toBeGreaterThan(40);
  const catalogue = new Map(plugin.commands.catalogue().map((c) => [c.id, c]));
  for (const id of ids) {
    const c = plugin.commands.get(id)!;
    expect(c, id).toBeDefined();
    expect(catalogue.get(id), id).toMatchObject({ title: c.title, listed: true });
    expect(
      plugin.commands.query(c.title).matches.map((m) => m.command.id),
      id,
    ).toContain(id);
  }
  const untold = [...catalogue.values()].filter((c) => c.unloaded).map((c) => c.id.split('.')[0]);
  for (const area of untold) expect([...Untold], area).toContain(area);
  expect(new Set(states())).toEqual(new Set(['stub']));
});

it('once its part loads a command asks for what its stub said, but for the parts named', async () => {
  const said = () => new Map(plugin.commands.catalogue().map((c) => [c.id, c.arguments.map((a) => a.name)]));
  const before = said();
  for (const e of lazy) await plugin.extensions.load(e.id);
  const after = said();
  const other = lazy
    .flatMap((e) => (e.stub!.commands ?? []).map((c) => c.id))
    .filter((id) => `${before.get(id)}` !== `${after.get(id)}`)
    .map((id) => id.split('.')[0]);
  expect([...new Set(other)].sort()).toEqual([...Untold].sort());
});

/** Kinds whose value the catalogue's reader knows by the kind alone (`CatalogueArgument.kind`). */
const Plain = new Set(['text', 'number', 'boolean', 'color', 'interval', 'vec3', 'mat4', 'line-graph', 'url']);

/** What of an argument, or of what is in it, a program could not fill and is not told why. */
function unfillable(a: CatalogueArgument, path: string): string[] {
  if (a.note || Plain.has(a.kind)) return [];
  const all = (list: readonly CatalogueArgument[] | undefined) =>
    list ? list.flatMap((x) => unfillable(x, `${path}.${x.name}`)) : [`${path}: ${a.kind}`];
  switch (a.kind) {
    case 'select':
    case 'multi-select':
      return a.options ? [] : [`${path}: ${a.kind}`];
    case 'group':
    case 'object-list':
      return all(a.arguments);
    case 'mapped':
    case 'conditioned':
      return a.variants && a.options?.length === Object.keys(a.variants).length
        ? Object.values(a.variants).flatMap((v) => all('kind' in v ? [v] : v))
        : [`${path}: ${a.kind}`];
    default:
      return [`${path}: ${a.kind}`];
  }
}

it('every argument of every command says how a program fills it, or why it cannot (ui’s commands §4.9)', () => {
  // the parts are loaded (the test before): nothing is left to say
  const all = plugin.commands.catalogue();
  expect(all.length).toBeGreaterThan(100);
  expect(all.filter((c) => c.unloaded)).toEqual([]);
  expect(all.flatMap((c) => c.arguments.flatMap((a) => unfillable(a, `${c.id}.${a.name}`)))).toEqual([]);
  const blank = all.flatMap((c) =>
    c.arguments.filter((a) => a.value === '' && !a.note).map((a) => `${c.id}.${a.name}`),
  );
  expect(blank).toEqual([]);
});
