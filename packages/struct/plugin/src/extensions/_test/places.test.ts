/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeAll, describe, expect, it } from 'vitest';
import { State } from '@molstar/core/reactive';
import type { StructPlugin } from '../../plugin.js';
import { testStructPlugin } from '../../testing.js';
import { type PlaceEntry, PlaceNames, PlacesModel } from '../places.js';
import { standIn, standLog, standStub } from './stand-in.js';

// plugin › Extensions › Places: each place's contract as a model, played with the stand-in (EC-40, EC-123, EC-202,
// EC-209, EC-220, EC-222, EC-321).

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});
beforeAll(async () => {
  await import('../../models/run-task.js');
});

async function placesOf(load = async () => standIn(standLog())) {
  plugin = await testStructPlugin({ extensions: [standStub(load)] });
  const p = plugin;
  const model = new PlacesModel({ extensions: p.extensions, report: () => {} });
  return { p, model };
}

const ids = (items: readonly { entry: PlaceEntry }[]) => items.map((i) => i.entry.id);

describe('the places as a model', () => {
  it('the one list: every place has a contract', () => {
    expect(PlaceNames).toHaveLength(22);
    expect(new Set(PlaceNames).size).toBe(PlaceNames.length);
  });

  it('EC-222, EC-40: built-ins first, then extensions in order; `when` asked again for each context', async () => {
    const { p, model } = await placesOf();
    await p.extensions.load('stand');
    // the viewer adds the built-ins first, then each extension's as composed
    model.add('viewer', [{ place: 'scene-other-row', id: 'viewer.row.assembly', label: 'Assembly' }]);
    model.add('stand', [
      {
        place: 'scene-other-row',
        id: 'stand.row.marker',
        label: 'Marker',
        when: (s: { chains: number }) => s.chains > 1,
      },
    ]);
    expect(ids(model.shown('scene-other-row', { chains: 2 }))).toEqual(['viewer.row.assembly', 'stand.row.marker']);
    // `when` false: not shown; re-asked for the next context (EC-40)
    expect(ids(model.shown('scene-other-row', { chains: 1 }))).toEqual(['viewer.row.assembly']);
  });

  it('EC-40: a `when` that is a state is read and watched, with the entries and the owners, so a view asks again', async () => {
    const { p, model } = await placesOf();
    await p.extensions.load('stand');
    const fetched = new State(false);
    model.add('stand', [{ place: 'scene-other-row', id: 'stand.row.fetched', label: 'Fetched', when: () => fetched }]);
    const watched = new Set<unknown>();
    expect(ids(model.shown('scene-other-row', {}, (s) => watched.add(s)))).toEqual([]);
    expect(watched).toEqual(new Set([model.version, p.extensions.list, fetched]));
    fetched.set(true);
    expect(ids(model.shown('scene-other-row', {}))).toEqual(['stand.row.fetched']);
  });

  it('EC-123, EC-321: an entry whose `when` throws is left out with one warning; the rest shows', async () => {
    plugin = await testStructPlugin();
    const issues: string[] = [];
    const model = new PlacesModel({ extensions: plugin.extensions, report: (i) => issues.push(i.code) });
    model.add('stand', [
      {
        place: 'atom-menu',
        id: 'stand.atom.broken',
        when: () => {
          throw new Error('no');
        },
      },
      { place: 'atom-menu', id: 'stand.atom.fine' },
    ]);
    expect(ids(model.shown('atom-menu', {}))).toEqual(['stand.atom.fine']);
    expect(ids(model.shown('atom-menu', {}))).toEqual(['stand.atom.fine']);
    expect(issues).toHaveLength(1);
    expect(issues).toContain('struct.place.when-threw');
  });

  it('EC-220: a lazy owner’s entry is its label, a placeholder and Retry; once loaded its own entries replace it', async () => {
    let broken = true;
    const { p, model } = await placesOf(async () => {
      if (broken) throw new Error('offline');
      return standIn(standLog());
    });
    model.add('stand', [{ place: 'home-import', id: 'stand.home.import', label: 'Stand-in' }], true);
    const [stub] = model.shown('home-import', {});
    expect(stub).toMatchObject({ kind: 'placeholder', owner: 'stand', state: 'stub', entry: { label: 'Stand-in' } });
    if (stub.kind !== 'placeholder') throw new Error('a placeholder');
    expect(await stub.retry()).toMatchObject({ ok: false });
    const [failed] = model.shown('home-import', {});
    expect(failed).toMatchObject({ kind: 'placeholder', state: 'failed', error: '"stand" could not load: offline' });
    broken = false;
    if (failed.kind !== 'placeholder') throw new Error('a placeholder');
    expect(await failed.retry()).toEqual({ ok: true });
    expect(model.shown('home-import', {})).toEqual([]);
    model.add('stand', [{ place: 'home-import', id: 'stand.home.form', label: 'Stand-in', view: 'the form' }]);
    expect(model.shown('home-import', {})).toMatchObject([{ kind: 'entry', entry: { view: 'the form' } }]);
    void p;
  });

  it('one card and one tool at a time: opening another closes it; Escape closes', async () => {
    plugin = await testStructPlugin();
    const model = new PlacesModel({ extensions: plugin.extensions, report: () => {} });
    model.add('stand', [
      { place: 'tool-mode', id: 'stand.tool.pick' },
      { place: 'tool-mode', id: 'viewer.tool.measure' },
    ]);
    model.open('tool-mode', 'stand.tool.pick');
    model.open('tool-mode', 'viewer.tool.measure');
    expect(model.active('tool-mode', {})).toBe('viewer.tool.measure');
    model.close('tool-mode');
    expect(model.active('tool-mode', {})).toBeUndefined();
  });

  it('EC-209: a conditional tab whose `when` turns false while open gives way to the one opened before', async () => {
    plugin = await testStructPlugin();
    const model = new PlacesModel({ extensions: plugin.extensions, report: () => {} });
    model.add('viewer', [{ place: 'rail-tab', id: 'viewer.tab.scene' }]);
    model.add('stand', [{ place: 'rail-tab', id: 'stand.tab.kin', when: (c: { loaded: boolean }) => c.loaded }]);
    model.open('rail-tab', 'viewer.tab.scene');
    model.open('rail-tab', 'stand.tab.kin');
    expect(model.active('rail-tab', { loaded: true })).toBe('stand.tab.kin');
    expect(model.active('rail-tab', { loaded: false })).toBe('viewer.tab.scene');
    expect(ids(model.shown('rail-tab', { loaded: false }))).toEqual(['viewer.tab.scene']);
  });

  it('a corner’s overlays past its cap go behind its button; two corners apart', async () => {
    plugin = await testStructPlugin();
    const model = new PlacesModel({ extensions: plugin.extensions, report: () => {}, maxPerGroup: 2 });
    model.add('stand', [
      { place: 'canvas-overlay', id: 'a', corner: 'bottom-left' },
      { place: 'canvas-overlay', id: 'b', corner: 'bottom-left' },
      { place: 'canvas-overlay', id: 'c', corner: 'bottom-left' },
      { place: 'canvas-overlay', id: 'd', corner: 'top-right' },
    ]);
    const g = model.grouped('canvas-overlay', {});
    expect(ids(g.get('bottom-left')!.shown)).toEqual(['a', 'b']);
    expect(ids(g.get('bottom-left')!.more)).toEqual(['c']);
    expect(ids(g.get('top-right')!.shown)).toEqual(['d']);
  });

  it('an id twice fails naming it; a removal takes an owner’s entries (an unmounted extension’s)', async () => {
    plugin = await testStructPlugin();
    const model = new PlacesModel({ extensions: plugin.extensions, report: () => {} });
    const remove = model.add('stand', [{ place: 'card', id: 'stand.card.fit' }]);
    expect(() => model.add('other', [{ place: 'card', id: 'stand.card.fit' }])).toThrow(
      expect.objectContaining({ code: 'struct.compose.duplicate-id' }),
    );
    const before = model.version.value;
    remove();
    expect(model.version.value).toBeGreaterThan(before);
    expect(model.shown('card', {})).toEqual([]);
  });

  it('a loaded entry takes its stub’s place (the same id), and a place opened on the stub stays open on it', async () => {
    const { p, model } = await placesOf();
    model.add('viewer', [{ place: 'card', id: 'viewer.card.export' }]);
    model.add('stand', [{ place: 'card', id: 'stand.card.fit', label: 'Fit' }], true);
    model.open('card', 'stand.card.fit');
    expect(model.shown('card', {})).toMatchObject([{ kind: 'entry' }, { kind: 'placeholder' }]);
    await p.extensions.load('stand');
    model.add('stand', [{ place: 'card', id: 'stand.card.fit', label: 'Fit', view: 'the form' }]);
    expect(model.shown('card', {})).toMatchObject([
      { kind: 'entry', entry: { id: 'viewer.card.export' } },
      { kind: 'entry', entry: { id: 'stand.card.fit', view: 'the form' } },
    ]);
    expect(model.active('card', {})).toBe('stand.card.fit');
  });
});
