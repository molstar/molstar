/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { until } from '@molstar/test-harness/wait';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { type Structure, StructureElement } from '@molstar/model/model/structure';
import type { StructPluginInternals } from '../../../plugin.js';
import { DefaultStructPluginSpec } from '../../../spec-default.js';
import { densityServerCif, recordingAssets, testStructPlugin } from '../../../testing.js';
import type { StreamingState } from '../index.js';
import { densityHeader } from './fixtures.js';

// A streamed region's histogram (plugin › Volumes › Streaming), over a recorded density server (no network): each
// channel's counts over the header's range, from the region read now; a new region (the focus moved) a new histogram,
// and `plugin.models.densityRegions` moves so a view reads again.

const Examples = new URL('../../../../../../../data/examples/', import.meta.url);

/** The regions a 9³ blob and a 5³ blob in turn (the tests run in any order): `served`, the last one's edge. */
let regions = 0;
let served = 0;
const recorded = recordingAssets((url) => {
  if (url === 'fixture:ds/x-ray/1cbs') return JSON.stringify(densityHeader());
  if (url.startsWith('fixture:ds/x-ray/1cbs/')) return densityServerCif({ n: (served = regions++ % 2 === 0 ? 9 : 5) });
  return undefined;
});

let plugin: StructPluginInternals;
let structure: string;
beforeAll(async () => {
  plugin = (await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    config: { volume: { streaming: { server: 'fixture:ds' } } },
    assets: recorded,
  })) as StructPluginInternals;
  const cif = readFileSync(new URL('1cbs_updated.cif', Examples), 'utf8');
  const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  structure = r.value!.structures[0];
  await plugin.settle();
});
afterAll(async () => {
  await plugin?.dispose();
});

const read = async () => {
  const r = await (
    plugin.commands as unknown as { run(id: string, a: object): Promise<{ value?: StreamingState }> }
  ).run('volume.get-streaming', { structure });
  return r.value!;
};
const total = (h: readonly number[] | undefined) => (h ?? []).reduce((a, b) => a + b, 0);

describe("a streamed region's histogram", () => {
  it('each channel counts the region read now over the header’s range; a new region, a new histogram', async () => {
    // off: no channel, no region read
    expect((await read()).channels).toEqual([]);
    expect(plugin.models.densityRegions.value.get(structure)).toBeUndefined();

    await (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<unknown> }).run(
      'volume.set-streaming',
      { structure },
      { origin: 'person' },
    );
    await plugin.settle();
    // shown beside the structure: the camera stays (graphics canvas.md, `addition`)
    const drawn = [...plugin.host.engine.state.data.cells.values()].filter((c) =>
      c.transform.transformer.id.endsWith('volume-streaming-visual'),
    );
    expect(drawn).toHaveLength(3);
    for (const c of drawn)
      expect((c.obj!.data as { repr: { state: { addition?: boolean } } }).repr.state.addition).toBe(true);
    const first = await read();
    const bins = plugin.config.volume.histogramBins;
    for (const c of first.channels) {
      expect(c.histogram).toHaveLength(bins);
      // every value of the region counted
      expect(total(c.histogram)).toBe(served ** 3);
    }
    // Fo-Fc's two levels: one map, one histogram
    expect(first.channels[1].histogram).toBe(first.channels[2].histogram);
    const seen = plugin.models.densityRegions.value.get(structure)!;
    expect(seen).toBeGreaterThan(0);

    // the focus moves (no run): the stream reads a new region; the regions' count moves, the histogram is the new one's
    const engine = plugin.host.engine;
    const s = engine.state.data.cells.get(structure)!.obj!.data as Structure;
    engine.managers.structure.focus.setFromLoci(StructureElement.Loci.firstResidue(StructureElement.Loci.all(s)));
    const before = regions;
    const edge = served;
    await until(() => !(regions === before));
    await plugin.settle();
    expect(regions).toBe(before + 1);
    expect(served).not.toBe(edge);
    expect(plugin.models.densityRegions.value.get(structure)!).toBeGreaterThan(seen);
    const next = await read();
    expect(next.channels.map((c) => total(c.histogram))).toEqual([served ** 3, served ** 3, served ** 3]);
  });

  it('a level edit is no region (the same data); a structure removed leaves no entry', async () => {
    // a structure of its own: the other test's stream untouched
    const cif = readFileSync(new URL('1cbs_updated.cif', Examples), 'utf8');
    const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
    if (!r.ok) throw new Error(r.message);
    const own = r.value!.structures[0];
    await plugin.settle();
    const run = (id: string, args: object) =>
      (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<{ ok: boolean }> }).run(
        id,
        args,
        {
          origin: 'person',
        },
      );
    await run('volume.set-streaming', { structure: own });
    await plugin.settle();
    const regionsNow = () => plugin.models.densityRegions.value.get(own);
    const seen = regionsNow();
    expect(seen).toBeGreaterThan(0);
    // a level, then a color: the behavior cell updated, its region the same
    await run('volume.set-streaming', { structure: own, channels: { '2fo-fc': { on: true, level: 2 } } });
    await plugin.settle();
    await run('volume.set-streaming', { structure: own, channels: { '2fo-fc': { on: true, color: 0x112233 } } });
    await plugin.settle();
    expect(regionsNow()).toBe(seen);
    // the structure removed: its stream gone, and its entry
    expect((await run('structure.remove', { structure: own })).ok).toBe(true);
    await plugin.settle();
    expect(plugin.models.densityRegions.value.has(own)).toBe(false);
  });
});
