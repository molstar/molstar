/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { DownloadDensity } from '@molstar/plugin/state/actions/volume';
import { PluginStateObject as SO } from '@molstar/plugin/state/objects';
import type { StructPluginInternals } from '../../../plugin.js';
import { DefaultStructPluginSpec } from '../../../spec-default.js';
import { ccp4Map, recordingAssets, testStructPlugin } from '../../../testing.js';

// The 2Fo-Fc map placed as v5 places it (plugin › Volumes): the same CCP4 bytes, served at PDBe's URL, loaded through
// v5's `DownloadDensity` and through `data.load-volume`, the volumes' grids compared (origin, cell, axis order). A map
// off its structure is then the map as served, drawn as v5 draws it.

/** A CCP4 map whose grid starts off the cell's origin (NCSTART, NRSTART, NSSTART) with its axes permuted (3, 1, 2). */
function offsetMap() {
  const { bytes } = ccp4Map('1tqn.ccp4', { n: 9, cell: 40 });
  const view = new DataView(bytes.buffer);
  view.setInt32(4 * 4, 5, true);
  view.setInt32(5 * 4, -3, true);
  view.setInt32(6 * 4, 11, true);
  // the cell sampled at 30 a side: 9 of them
  for (const w of [7, 8, 9]) view.setInt32(w * 4, 30, true);
  view.setInt32(16 * 4, 3, true);
  view.setInt32(17 * 4, 1, true);
  view.setInt32(18 * 4, 2, true);
  return bytes;
}

const Url = 'https://www.ebi.ac.uk/pdbe/coordinates/files/1tqn.ccp4';
const bytes = offsetMap();
let p: StructPluginInternals;
beforeAll(async () => {
  p = (await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    assets: recordingAssets((url) => (url === Url ? bytes : undefined)),
    config: { security: { host: 'app' } },
  })) as StructPluginInternals;
});
afterAll(async () => {
  await p?.dispose();
});

/** What places a volume's grid: its transform, its dimensions and axis order. */
function placement(ref: string) {
  const v = p.host.engine.state.data.cells.get(ref)?.obj?.data as SO.Volume.Data['data'];
  return JSON.parse(
    JSON.stringify({
      transform: v.grid.transform,
      dimensions: v.grid.cells.space.dimensions,
      axisOrder: v.grid.cells.space.axisOrderSlowToFast,
    }),
  );
}

describe("1tqn's 2Fo-Fc map is placed as v5 places it", () => {
  it('the same bytes through v5 and through data.load-volume: the same grid transform', async () => {
    const ours = await p.api.data.loadVolume({ id: '1tqn' });
    expect(ours.ok, ours.ok ? '' : ours.message).toBe(true);
    const ourRef = (ours.value as { made: { ref: string; kind: string }[] }).made.find((m) => m.kind === 'volume')!.ref;
    const engine = p.host.engine;
    const before = new Set(engine.state.data.cells.keys());
    // v5's run copies nothing ours made: the map is downloaded again (`copy` is ours only)
    await engine.runTask(
      engine.state.data.applyAction(DownloadDensity as never, {
        source: { name: 'pdb-xray', params: { provider: { id: '1tqn', server: 'pdbe' }, type: '2fofc' } },
      }),
    );
    const v5Ref = [...engine.state.data.cells.keys()].find(
      (k) => !before.has(k) && engine.state.data.cells.get(k)?.obj instanceof SO.Volume.Data,
    )!;
    expect(v5Ref).toBeDefined();
    const theirs = placement(v5Ref);
    expect(placement(ourRef)).toEqual(theirs);
    // the grid starts where the file says, in the file's axis order: not at the cell's origin
    expect(theirs.transform.kind).toBe('spacegroup');
    expect(theirs.transform.fractionalBox.min.some((x: number) => x !== 0)).toBe(true);
  });
});
