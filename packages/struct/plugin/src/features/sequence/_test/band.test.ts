/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The band's commands (plugin › Sequence, Band) on 1TUP (three protein chains, two DNA strands): chains, tracks and
// colors are the document's (one step each, undone, the shown structure described again); style and legend the view's;
// follow the behavior's switch.

import { readFileSync } from 'node:fs';
import { address, type Node } from '@molstar/core/repr/tree';
import { location, type SeqViewer, structureFacts } from '@molstar/seq-viewer/headless';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { afterEach, describe, expect, it } from 'vitest';
import type { LoadResult } from '../../../load/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import { checkConformance } from '../../../commands/conformance.js';
import { testStructPlugin } from '../../../testing.js';
import { Focus } from '../../focus/index.js';
import { Hover } from '../../hover/index.js';
import { Selection } from '../../selection/index.js';
import { buildLinkTable, DescribedComplex, lociOfTarget, targetOfLoci } from '../describe.js';
import { Sequence } from '../index.js';
import type { LazyStructExtension, StructFeature } from '../../../spec.js';

const Examples = new URL('../../../../../../../data/examples/', import.meta.url);

let p: StructPluginInternals | undefined;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

/** An extension's tracks (plugin › Sequence › Tracks): one drawing a ruler, one that throws. */
const Tracks: StructFeature = {
  id: 'tracks-test',
  title: 'Tracks test',
  sequenceTracks: [
    { id: 'tracks_test.ruler', label: 'Test ruler', layer: () => ({ type: 'ruler' }) },
    {
      id: 'tracks_test.broken',
      label: 'Broken',
      layer: () => {
        throw new Error('no data');
      },
    },
  ],
};

/**
 * A lazy extension's track (plugin › Sequence › Tracks): its stub lists it; the loaded part draws it from the
 * structure's data (`strict`: a loaded part declaring a track its stub does not, which fails the load).
 */
function lazyTracks(strict = true, auto = false): LazyStructExtension {
  return {
    id: 'lazy-tracks',
    title: 'Lazy tracks',
    stub: { sequenceTracks: [{ id: 'lazy_tracks.units', label: 'Units', ...(auto ? { auto: () => true } : {}) }] },
    load: async () => ({
      id: 'lazy-tracks',
      title: 'Lazy tracks',
      sequenceTracks: [
        {
          id: 'lazy_tracks.units',
          label: 'Units',
          layer: ({ data }) => ({ type: 'ruler', units: data?.units.length }),
        },
        ...(strict ? [] : [{ id: 'lazy_tracks.extra', label: 'Extra', layer: () => ({ type: 'ruler' }) }]),
      ],
    }),
  };
}

async function make(extra: StructFeature[] = [], extensions: LazyStructExtension[] = []) {
  p = (await testStructPlugin({
    features: [Selection, Focus, Hover, Sequence, ...extra],
    ...(extensions.length ? { extensions } : {}),
  })) as StructPluginInternals;
  const bytes = new Uint8Array(readFileSync(new URL('1tup.bcif', Examples)));
  const r = await p.commands.run('data.load-files', { files: [{ name: '1tup.bcif', bytes }] });
  if (!r.ok) throw new Error(r.message);
  await p.settle();
  return { q: p, ref: (r.value as LoadResult).structures[0] };
}

async function ok(r: Promise<{ ok: boolean; message?: string; result?: { changed?: boolean } }>) {
  const out = await r;
  if (!out.ok) throw new Error(out.message);
  await p!.settle();
  return out;
}

const viewerOf = (q: StructPluginInternals) => q.models.sequence.current as SeqViewer;
const chains = (q: StructPluginInternals) => {
  const v = viewerOf(q);
  const model = v.spec.model.value;
  return structureFacts({ model, overlay: v.store.currentOverlay(model) }, DescribedComplex)!.units.map((u) => u.chain);
};
/** The described view's nodes of a kind: their ids, and the layers' params (the text view repeats the first's). */
function nodes(q: StructPluginInternals, kind: string): Node[] {
  const out: Node[] = [];
  const walk = (n: Node) => {
    if (n.kind === kind) out.push(n);
    if (n.kind === 'view' && n.id === 'text') return;
    for (const c of n.children ?? []) walk(c);
  };
  walk(viewerOf(q).spec.root.value);
  return out;
}
const steps = (q: StructPluginInternals) => q.models.history.steps.value.length;

describe("Everything (v5's mode): ligands, ions and water in the band", () => {
  it('set-everything adds a chip a non-polymer unit, one step; off and undo take them away', async () => {
    const { q, ref } = await make();
    const polymers = chains(q);
    expect(polymers).toEqual(['A', 'B', 'C', 'D', 'E']);
    const before = steps(q);
    await ok(q.commands.run('sequence.set-everything', { on: true }));
    expect(steps(q)).toBe(before + 1);
    expect(q.models.sequence.band(ref).kinds).toEqual(['ligands', 'ions', 'water', 'sugars']);
    const all = chains(q);
    expect(all.slice(0, 5)).toEqual(polymers);
    // 1TUP's zinc ions and its water: units of their own chains
    expect(all.length).toBeGreaterThan(5);
    expect(nodes(q, 'molecule').map((n) => n.params?.class)).toEqual(expect.arrayContaining(['ion', 'water']));
    expect((await ok(q.commands.run('sequence.set-everything', { on: true }))).result?.changed).toBe(false);
    await ok(q.commands.run('sequence.set-everything', { on: false }));
    expect(chains(q)).toEqual(polymers);
    expect(q.models.sequence.band(ref).kinds).toEqual([]);
    await ok(q.commands.run('history.undo'));
    expect(chains(q)).toEqual(all);
  });

  it('a chip is linked: its residue is the engine’s atoms and the engine’s atoms are its position', async () => {
    const { q, ref } = await make();
    await ok(q.commands.run('sequence.set-everything', { on: true }));
    const v = viewerOf(q);
    const model = v.spec.model.value;
    const facts = structureFacts({ model, overlay: v.store.currentOverlay(model) }, DescribedComplex)!;
    const structure = q.models.scene.structureData(ref)!;
    const table = buildLinkTable(structure, facts);
    const ion = facts.units.find((u) => u.kind === 'other' && u.length === 1)!;
    expect(ion).toBeDefined();
    const target = location({ parts: [{ system: ion.address, ranges: Int32Array.from([0, 1]) }] });
    const loci = lociOfTarget(table, target)!;
    expect(StructureElement.Loci.size(loci)).toBeGreaterThan(0);
    // the same atoms back are the same position of the same unit
    const back = targetOfLoci(table, loci)!;
    expect(back.parts.map((p) => [p.system, [...p.ranges]])).toEqual([[ion.address, [0, 1]]]);
  });
});

describe('the band: chains, tracks, colors (the document)', () => {
  it('set-chains shows those chains, one step; undo shows every chain again', async () => {
    const { q, ref } = await make();
    expect(chains(q)).toEqual(['A', 'B', 'C', 'D', 'E']);
    const before = steps(q);
    await ok(q.commands.run('sequence.set-chains', { chains: ['C', 'A'] }));
    expect(steps(q)).toBe(before + 1);
    expect(q.models.sequence.band(ref).chains).toEqual(['C', 'A']);
    expect(chains(q)).toEqual(['A', 'C']);
    await ok(q.commands.run('history.undo'));
    expect(q.models.sequence.band(ref).chains).toBe('all');
    expect(chains(q)).toEqual(['A', 'B', 'C', 'D', 'E']);
    await ok(q.commands.run('history.redo'));
    expect(chains(q)).toEqual(['A', 'C']);
  });

  it('apart: a section a chain; the same again changes nothing', async () => {
    const { q } = await make();
    await ok(q.commands.run('sequence.set-chains', { chains: 'all', apart: true }));
    expect(nodes(q, 'section').map((n) => n.id)).toEqual(['u0', 'u1', 'u2', 'u3', 'u4']);
    const again = await ok(q.commands.run('sequence.set-chains', { chains: 'all', apart: true }));
    expect(again.result?.changed).toBe(false);
  });

  it('a chain the structure lacks is refused, naming what it has', async () => {
    const { q } = await make();
    const r = await q.commands.run('sequence.set-chains', { chains: ['Z'] });
    expect(r).toMatchObject({ ok: false, code: 'invalid' });
    expect(r.message).toContain('Z');
  });

  it('by default the ruler, the residues and the secondary structure, named as the band names them; a ranges node a chain', async () => {
    const { q } = await make();
    expect(nodes(q, 'track').map((n) => [n.id, n.params?.label])).toEqual([
      ['ruler', 'Ruler'],
      ['letters', 'Residues'],
      ['secondary', 'Secondary structure'],
    ]);
    expect(q.models.sequence.tracks.map((t) => t.label)).toEqual(['Ruler', 'Residues', 'Secondary structure']);
    // 1TUP's three protein chains (after its two DNA strands, which have none) have the file's helices and strands
    const ranges = nodes(q, 'ranges');
    expect(ranges.map((n) => n.id)).toEqual(['ss-u2', 'ss-u3', 'ss-u4']);
    // the builder's columns: positions as typed arrays, the classes a dictionary
    const rows = ranges[0].params?.rows as {
      start: ArrayLike<number>;
      end: ArrayLike<number>;
      category: { dict: string[]; codes: ArrayLike<number> };
    };
    expect(new Set(rows.category.dict)).toEqual(new Set(['helix', 'strand', 'turn']));
    expect(rows.category.codes.length).toBe(rows.start.length);
    for (let i = 0; i < rows.start.length; i++) expect(rows.end[i]).toBeGreaterThan(rows.start[i]);
    expect(nodes(q, 'layer').filter((n) => n.params?.type === 'secondary')).toHaveLength(3);
    // the track off: no ranges described
    await ok(q.commands.run('sequence.remove-track', { track: 'secondary' }));
    expect(nodes(q, 'ranges')).toHaveLength(0);
  });

  it('add-track and remove-track: a track added at the end, removed; an unknown track refused', async () => {
    const { q, ref } = await make();
    await ok(q.commands.run('sequence.set-tracks', { tracks: ['letters'] }));
    await ok(q.commands.run('sequence.add-track', { track: 'ruler' }));
    expect(nodes(q, 'track').map((n) => n.id)).toEqual(['letters', 'ruler']);
    expect((await ok(q.commands.run('sequence.add-track', { track: 'ruler' }))).result?.changed).toBe(false);
    await ok(q.commands.run('sequence.remove-track', { structure: ref, track: 'letters' }));
    expect(nodes(q, 'track').map((n) => n.id)).toEqual(['ruler']);
    await ok(q.commands.run('history.undo'));
    expect(nodes(q, 'track').map((n) => n.id)).toEqual(['letters', 'ruler']);
    const r = await q.commands.run('sequence.add-track', { track: 'contacts' });
    expect(r).toMatchObject({ ok: false, code: 'invalid' });
  });

  it("an extension's tracks after the built-ins: one drawn, one that throws left out with one warning, the band kept (EC-123)", async () => {
    const { q } = await make([Tracks]);
    expect(q.models.sequence.tracks.map((t) => t.id)).toEqual([
      'ruler',
      'letters',
      'secondary',
      'tracks_test.ruler',
      'tracks_test.broken',
    ]);
    await ok(q.commands.run('sequence.set-tracks', { tracks: ['letters'] }));
    await ok(q.commands.run('sequence.add-track', { track: 'tracks_test.ruler' }));
    expect(nodes(q, 'track').map((n) => n.id)).toEqual(['letters', 'tracks_test.ruler']);
    expect(nodes(q, 'layer').find((n) => n.id === 'tracks_test.ruler')?.params).toMatchObject({ type: 'ruler' });
    await ok(q.commands.run('sequence.add-track', { track: 'tracks_test.broken' }));
    await ok(q.commands.run('sequence.remove-track', { track: 'letters' }));
    expect(nodes(q, 'track').map((n) => n.id)).toEqual(['tracks_test.ruler']);
    const warned = q.log.issues.value.filter((i) => i.code === 'struct.sequence.track-failed');
    expect(warned).toHaveLength(1);
    expect(warned[0]).toMatchObject({ severity: 'warning', source: 'tracks_test.broken' });
  });

  it("a lazy extension's track: listed from its stub, a band command loads it, drawn from the structure's data", async () => {
    const { q } = await make([], [lazyTracks()]);
    expect(q.models.sequence.tracks.map((t) => t.id)).toContain('lazy_tracks.units');
    const state = () => q.extensions.list.value.find((e) => e.id === 'lazy-tracks')?.state;
    expect(state()).toBe('stub');
    await ok(q.commands.run('sequence.set-tracks', { tracks: ['letters', 'lazy_tracks.units'] }));
    expect(state()).toBe('loaded');
    const layer = nodes(q, 'layer').find((n) => n.id === 'lazy_tracks.units');
    expect(layer?.params).toMatchObject({ type: 'ruler' });
    expect((layer?.params as { units?: number }).units).toBeGreaterThan(0);
    expect(q.log.issues.value.filter((i) => i.code === 'struct.sequence.track-failed')).toEqual([]);
  });

  it('a lazy track shown by default (its `auto`) or by a restored band: the band loads its part and draws it, no warning', async () => {
    const { q, ref } = await make([], [lazyTracks(true, true)]);
    expect(q.models.sequence.band(ref).tracks).toEqual(['ruler', 'letters', 'secondary', 'lazy_tracks.units']);
    await q.settle();
    expect(q.extensions.list.value.find((e) => e.id === 'lazy-tracks')?.state).toBe('loaded');
    expect(nodes(q, 'layer').find((n) => n.id === 'lazy_tracks.units')?.params).toMatchObject({ type: 'ruler' });
    expect(q.log.issues.value.filter((i) => i.code === 'struct.sequence.track-failed')).toEqual([]);
  });

  it("a track's values: a Seq* values node an entity on its sequence, the layer drawn over it", async () => {
    const values: LazyStructExtension = {
      id: 'lazy-values',
      title: 'Lazy values',
      stub: { sequenceTracks: [{ id: 'lazy_values.signal', label: 'Signal', auto: () => true }] },
      load: async () => ({
        id: 'lazy-values',
        title: 'Lazy values',
        sequenceTracks: [
          {
            id: 'lazy_values.signal',
            label: 'Signal',
            layer: () => ({ type: 'values', color: 'token:value', values: new Map([[0, [1, Number.NaN, 3]]]) }),
          },
        ],
      }),
    };
    const { q } = await make([], [values]);
    await q.settle();
    const layer = nodes(q, 'layer').find((n) => n.id === 'lazy_values.signal');
    // Seq* normalizes its spec: the layer's data ref is its address atom
    expect(layer?.params).toMatchObject({
      type: 'values',
      color: 'token:value',
      data: address('/data/lazy_values.signal-e0'),
    });
    expect(layer?.params).not.toHaveProperty('values');
    const data = nodes(q, 'values').find((n) => n.id === 'lazy_values.signal-e0');
    expect([...(data?.params?.values as Float32Array)]).toEqual([1, Number.NaN, 3]);
  });

  it('a loaded part with a track its stub does not declare fails its load; the band is unchanged', async () => {
    const { q } = await make([], [lazyTracks(false)]);
    const r = await q.commands.run('sequence.add-track', { track: 'lazy_tracks.units' });
    expect(r.ok).toBe(false);
    expect(r.message).toContain('lazy_tracks.extra');
    expect(nodes(q, 'track').map((n) => n.id)).not.toContain('lazy_tracks.units');
  });

  it("set-colors: the letters' scheme; default takes it back", async () => {
    const { q } = await make();
    await ok(q.commands.run('sequence.set-colors', { theme: 'hydrophobicity' }));
    const letters = () => nodes(q, 'layer').find((n) => n.id === 'letters')!;
    expect(letters().params?.color).toMatchObject({ kind: 'scheme', params: { name: 'hydrophobicity' } });
    await ok(q.commands.run('sequence.set-colors', { theme: 'default' }));
    expect(letters().params?.color).toBeUndefined();
  });

  it('a band set for a structure the band does not show is kept for when it does', async () => {
    const { q, ref } = await make();
    await ok(q.commands.run('sequence.show', { structure: null }));
    await ok(q.commands.run('sequence.set-chains', { structure: ref, chains: ['A'] }));
    await ok(q.commands.run('sequence.show', { structure: ref }));
    expect(chains(q)).toEqual(['A']);
    // nothing shown and no structure named: nothing to set
    await ok(q.commands.run('sequence.show', { structure: null }));
    const r = await q.commands.run('sequence.add-track', { track: 'ruler' });
    expect(r).toMatchObject({ ok: false });
    expect(r.ok || r.detail?.code).toBe('struct.scene.not-found');
  });
});

describe('the chains as a state', () => {
  it('asked as the scene first tells the structure, filled with its data; read again at a rebuild; let go when the structure goes', async () => {
    p = (await testStructPlugin({ features: [Selection, Focus, Hover, Sequence] })) as StructPluginInternals;
    const q = p;
    let early: { value: readonly { id: string }[] } | undefined;
    let before = -1;
    // the first root as the scene tells it: the inspector may be opened then
    const off = q.models.scene.roots.listen((roots) => {
      if (early || !roots[0]) return;
      early = q.models.sequence.chainsOf(roots[0].id);
      before = early.value.length;
    });
    const bytes = new Uint8Array(readFileSync(new URL('1tup.bcif', Examples)));
    const r = await q.commands.run('data.load-files', { files: [{ name: '1tup.bcif', bytes }] });
    if (!r.ok) throw new Error(r.message);
    await q.settle();
    off();
    expect(before).toBeLessThanOrEqual(5);
    expect(early!.value.map((c) => c.id)).toEqual(['A', 'B', 'C', 'D', 'E']);
    const ref = (r.value as LoadResult).structures[0];
    const list = q.models.sequence.chainsOf(ref);
    const was = list.value;
    // a rebuild (another assembly): the list read again from the new data
    const asm = await q.commands.run('structure.set-assembly', { structure: ref, assembly: 'model' });
    expect(asm.ok, asm.ok ? '' : asm.message).toBe(true);
    await q.settle();
    expect(list.value).not.toBe(was);
    expect(q.models.sequence.shownChains.value).toBe(list.value);
    await q.commands.run('session.clear', { confirm: true });
    await q.settle();
    expect(list.value).toEqual([]);
    expect((q.models.sequence as unknown as { chainStates: number }).chainStates).toBe(0);
  });
});

describe('the band: style, legend, follow (the view)', () => {
  it('style and legend are view state: no step', async () => {
    const { q } = await make();
    const before = steps(q);
    await ok(q.commands.run('sequence.set-style', { style: 'text' }));
    expect(q.models.sequence.style.value).toBe('text');
    await ok(q.commands.run('sequence.set-legend', { visible: false }));
    expect(q.models.sequence.legend.value).toBe(false);
    expect((await ok(q.commands.run('sequence.set-legend', { visible: false }))).result?.changed).toBe(false);
    expect(steps(q)).toBe(before);
  });

  it("style shows the description's tracks or text view: a view's choice, no step, the spec unchanged", async () => {
    const { q } = await make();
    const shown = () => viewerOf(q).view.view.value;
    // two views of one description: tracks first, lines of letters second
    expect(nodes(q, 'view').map((v) => v.params?.layout ?? 'tracks')).toEqual(['tracks', 'text']);
    // the text's column centred, no height of its own (the host's room: the band's pane)
    const text = nodes(q, 'view').find((v) => v.id === 'text')!;
    expect(text.children?.map((c) => [c.params?.align, c.params?.height])).toEqual([['center', undefined]]);
    // one numbering: the text's lines and group ends, no ruler track (the tracks view keeps its ruler)
    const trackIds = (v: Node) => (v.children?.[0].children ?? []).filter((c) => c.kind === 'track').map((c) => c.id);
    expect(trackIds(text)).toEqual(['letters', 'secondary']);
    expect(trackIds(nodes(q, 'view').find((v) => v.id === 'main')!)).toEqual(['ruler', 'letters', 'secondary']);
    expect(shown()).toBeUndefined();
    const before = steps(q);
    const root = viewerOf(q).spec.root.value;
    await ok(q.commands.run('sequence.set-style', { style: 'text' }));
    expect(shown()).toBe('/views/text');
    expect(viewerOf(q).spec.root.value).toBe(root);
    // a structure described again (a chain picked) keeps the style's view
    await ok(q.commands.run('sequence.set-chains', { chains: ['A'] }));
    expect(shown()).toBe('/views/text');
    // compact: the text view in Seq*'s compact density, a view's choice too
    await ok(q.commands.run('sequence.set-style', { style: 'compact' }));
    expect(shown()).toBe('/views/text');
    expect(viewerOf(q).textDensity).toBe('compact');
    await ok(q.commands.run('sequence.set-style', { style: 'text' }));
    expect(viewerOf(q).textDensity).toBe('regular');
    await ok(q.commands.run('sequence.set-style', { style: 'tracks' }));
    expect(shown()).toBeUndefined();
    expect(steps(q)).toBe(before + 1);
  });

  it("apart: the text view is one section of the complex, never every chain's again", async () => {
    const { q } = await make();
    await ok(q.commands.run('sequence.set-chains', { chains: 'all', apart: true }));
    const views = nodes(q, 'view');
    const count = (v: Node) => (v.children ?? []).filter((c) => c.kind === 'section').length;
    expect(views.map(count)).toEqual([5, 1]);
  });

  it("follow: a link may not, a host's is held for the run; only a person's is kept", async () => {
    const { q } = await make();
    const kept = () =>
      (q.models.settings.get('behaviors') as Record<string, unknown> | undefined)?.['sequence.behavior.follow'];
    // a link may not flip it at all
    expect(await q.commands.run('sequence.follow', { on: false }, { origin: 'link' })).toMatchObject({ ok: false });
    expect(q.behaviors.enabled('sequence.behavior.follow')).toBe(true);
    // a host's is held for the run, never the person's kept layer
    const r = await q.commands.run('sequence.follow', { on: false }, { origin: 'host' });
    expect(r.ok, r.message).toBe(true);
    expect(q.behaviors.enabled('sequence.behavior.follow')).toBe(false);
    expect(kept()).toBeUndefined();
    await ok(q.commands.run('sequence.follow', { on: false }));
    expect(kept()).toMatchObject({ enabled: false });
  });

  it('follow switches the follow behavior', async () => {
    const { q } = await make();
    await ok(q.commands.run('sequence.follow', { on: false }));
    expect(q.behaviors.enabled('sequence.behavior.follow')).toBe(false);
    await ok(q.commands.run('sequence.follow', { on: true }));
    expect(q.behaviors.enabled('sequence.behavior.follow')).toBe(true);
  });
});

describe('the band conformance', () => {
  it('every band command conforms: params, results, effect, undo (the level a plain record)', async () => {
    const { q, ref } = await make();
    const own = (id: string) =>
      /^sequence\.(set-chains|add-track|remove-track|set-tracks|set-colors|set-style|set-legend|follow)$/.test(id);
    const cases: Record<string, object> = {
      'sequence.set-chains': { structure: ref, chains: ['A', 'B'] },
      'sequence.add-track': { structure: ref, track: 'ruler' },
      'sequence.remove-track': { structure: ref, track: 'letters' },
      'sequence.set-tracks': { structure: ref, tracks: ['ruler', 'letters'] },
      'sequence.set-colors': { structure: ref, theme: 'hydrophobicity' },
      'sequence.set-style': { style: 'text' },
      'sequence.set-legend': { visible: false },
      'sequence.follow': { on: false },
    };
    const skip = Object.fromEntries(
      q.commands.commands.value.filter((c) => !own(c.id)).map((c) => [c.id, 'not the band’s']),
    );
    expect(await checkConformance(q, { cases, skip })).toEqual([]);
    expect(
      q.commands.commands.value
        .map((c) => c.id)
        .filter(own)
        .sort(),
    ).toEqual(Object.keys(cases).sort());
  });
});
