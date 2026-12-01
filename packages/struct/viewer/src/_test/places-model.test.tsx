// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// One places model (plugin › Extensions › Places; viewer › Places): the viewer holds its places in the plugin's
// `PlacesModel`, the spec's parts first, then each extension's viewer part by its id; a lazy viewer part's rows are its
// stubs (placeholders) until its plugin part loads, then its loaded rows over them; a viewer part without its plugin
// part, or two parts with one id, fail creation (EC-221).

import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { PlacesModel } from '@molstar/struct-plugin/extensions/places';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { createStructViewer, DefaultStructViewerSpec, type StructViewerSpec } from '../index.js';
import { load1cbs, microtasks, mountViewer } from './fixture.js';
import {
  lazyMarker,
  markerRow,
  type StandInLog,
  standInExtension,
  standInPlaces,
  standInSwitches,
} from './stand-in.js';

const log: StandInLog = { pings: [] };
const marker = lazyMarker();
/** A lazy extension whose viewer part's chunk fails while `broken`, and one whose rows take an id already taken. */
let broken = true;
const lazyPart = (id: string) => ({ id, title: id, stub: {}, load: async () => ({ id, title: id }) });
const stubRow = (id: string) => ({ place: 'scene-other-row', id: `${id}.row.main`, label: id }) as const;
let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [standInExtension(log), marker.plugin, lazyPart('flaky'), lazyPart('clash')],
  });
  await load1cbs(plugin);
});
afterAll(async () => {
  await plugin?.dispose();
});
let close: (() => Promise<void>) | undefined;
afterEach(async () => {
  await close?.();
  close = undefined;
});

async function mount(spec: Partial<StructViewerSpec>) {
  const m = await mountViewer(plugin, { ...DefaultStructViewerSpec(), ...spec });
  close = m.close;
  return m;
}

const structure = () => plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
/** The rows an extension adds (the viewer's own default rows, the Unit cell's, left out). */
const extensionRows = <T extends { owner: string }>(rows: readonly T[]) => rows.filter((r) => r.owner !== 'viewer');
const owned = (items: readonly { owner: string; kind: string; entry: { id: string } }[]) =>
  items.map((i) => `${i.owner}:${i.kind}:${i.entry.id}`);

describe('one places model', () => {
  it("the spec's parts, then each viewer part's by its id, in the plugin's places model", async () => {
    const on = standInSwitches();
    const d = DefaultStructViewerSpec();
    const m = await mount({ places: d.places, extensions: [{ id: 'stand', places: standInPlaces(on) }] });
    const { model } = m.viewer.places;
    expect(model).toBeInstanceOf(PlacesModel);
    const at = { plugin, structure: structure() };
    // the extension's rows (the viewer's Unit cell row shows once its part has loaded: by another test, in any order)
    expect(owned(extensionRows(model.shown('scene-other-row', at)))).toEqual(['stand:entry:stand.row.other']);
    expect(owned(model.shown('atom-menu', { target: 'A:1' }))).toEqual(['stand:entry:stand.atom-menu.ping']);
    // the viewer's own parts are the model's too (the built-ins first)
    expect(owned(model.shown('rail-tab', m.viewer)).slice(0, 2)).toEqual([
      'viewer:entry:core.tab.home',
      'viewer:entry:core.tab.scene',
    ]);
    // a `when` that is a state is asked in the model, its state given to the caller (EC-40)
    on.other.set(false);
    expect(extensionRows(model.shown('scene-other-row', at))).toEqual([]);
  });

  it('EC-221: a viewer part without its plugin part fails creation naming it; two parts with one id fail', async () => {
    const el = document.createElement('div');
    const d = DefaultStructViewerSpec();
    await expect(
      createStructViewer(plugin, el, { ...d, extensions: [{ id: 'nobody', places: [] }] }),
    ).rejects.toMatchObject({ code: 'struct.viewer.unknown-extension' });
    await expect(
      createStructViewer(plugin, el, { ...d, places: [...d.places, markerRow(), markerRow()] }),
    ).rejects.toMatchObject({ code: 'struct.compose.duplicate-id' });
    expect(el.childNodes.length).toBe(0);
  });

  it('a lazy viewer part: its stub row a placeholder until its plugin part loads; then its loaded row over it', async () => {
    const m = await mount({ extensions: [marker.viewer] });
    const { model } = m.viewer.places;
    const at = { plugin, structure: structure() };
    const [stub] = extensionRows(model.shown('scene-other-row', at));
    expect(stub).toMatchObject({ kind: 'placeholder', owner: 'marker', state: 'stub', entry: { label: 'Marker' } });
    expect((stub.entry as { view?: unknown }).view).toBeUndefined();
    // its first use loads the plugin part; the viewer part follows it, its row over the stub's
    if (stub.kind !== 'placeholder') throw new Error('a placeholder');
    expect(await stub.retry()).toEqual({ ok: true });
    await microtasks(8);
    const [row] = extensionRows(model.shown('scene-other-row', at));
    expect(row).toMatchObject({ kind: 'entry', owner: 'marker', entry: { id: 'marker.row.main' } });
    expect((row.entry as { view?: unknown }).view).toBeDefined();
  });

  it('a lazy viewer part whose chunk fails: its stub stays, failed with its error; Retry asks the chunk again', async () => {
    let asked = 0;
    const flaky = {
      id: 'flaky',
      stub: { places: [stubRow('flaky')] },
      async load() {
        asked++;
        if (broken) throw new Error('offline');
        return { id: 'flaky', places: [{ ...stubRow('flaky'), line: undefined }] };
      },
    };
    const m = await mount({ extensions: [flaky] });
    const { model } = m.viewer.places;
    const at = { plugin, structure: structure() };
    const [stub] = extensionRows(model.shown('scene-other-row', at));
    if (stub.kind !== 'placeholder') throw new Error('a placeholder');
    expect(await stub.retry()).toMatchObject({ ok: false, message: 'offline' });
    await microtasks(8);
    const [failed] = extensionRows(model.shown('scene-other-row', at));
    expect(failed).toMatchObject({ kind: 'placeholder', state: 'failed', error: 'offline' });
    broken = false;
    if (failed.kind !== 'placeholder') throw new Error('a placeholder');
    expect(await failed.retry()).toEqual({ ok: true });
    expect(asked).toBe(2);
    expect(extensionRows(model.shown('scene-other-row', at))).toMatchObject([
      { kind: 'entry', entry: { id: 'flaky.row.main' } },
    ]);
  });

  it('a lazy viewer part whose rows take an id already taken: failed the same way, never "Loading…" for ever', async () => {
    const clash = {
      id: 'clash',
      stub: { places: [stubRow('clash')] },
      load: async () => ({ id: 'clash', places: [stubRow('clash'), { ...stubRow('clash'), id: 'core.tab.home' }] }),
    };
    const m = await mount({ extensions: [clash] });
    const { model } = m.viewer.places;
    const at = { plugin, structure: structure() };
    const [stub] = extensionRows(model.shown('scene-other-row', at));
    if (stub.kind !== 'placeholder') throw new Error('a placeholder');
    expect(await stub.retry()).toMatchObject({ ok: false });
    await microtasks(8);
    expect(extensionRows(model.shown('scene-other-row', at))).toMatchObject([{ kind: 'placeholder', state: 'failed' }]);
  });

  it("a mounted extension removed from the plugin: its viewer part's entries go with it", async () => {
    const remove = await plugin.extensions.mount({ id: 'mounted', title: 'Mounted' });
    const m = await mount({ extensions: [{ id: 'mounted', places: [{ ...stubRow('mounted') }] }] });
    const at = { plugin, structure: structure() };
    expect(owned(extensionRows(m.viewer.places.model.shown('scene-other-row', at)))).toEqual([
      'mounted:entry:mounted.row.main',
    ]);
    await remove();
    await microtasks(4);
    expect(extensionRows(m.viewer.places.model.shown('scene-other-row', at))).toEqual([]);
  });
});
