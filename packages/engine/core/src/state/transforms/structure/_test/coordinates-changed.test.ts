/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { StructureElement, type Structure } from '@molstar/model/model/structure';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { MultiStructureSelectionFromBundle } from '@molstar/engine/state/transforms/structure/selection';
import {
  ModelFromTrajectory,
  TrajectoryFromModelAndCoordinates,
} from '@molstar/engine/state/transforms/structure/hierarchy';
import { CoordinatesFromDcd } from '@molstar/engine/state/formats/coordinates/dcd';
import { createPlaybackPlugin } from '../../../animation/_test/harness.js';

const Files = new URL('../../../../../../../../data/examples/trajectory/', import.meta.url);

// A distance on a structure of a topology and its coordinates (core's `_spec/dependencies.md` §4): the coordinates
// changed, the trajectory is made again because it depends on them, and the measurement because it depends on what is
// below the trajectory.
describe('the coordinates of a trajectory changed', () => {
  it('what is measured on it is measured again', async () => {
    const { plugin } = await createPlaybackPlugin(DefaultPluginSpec());
    const state = plugin.state.data;
    const pdb = await plugin.builders.data.rawData({ data: readFileSync(new URL('protein.pdb', Files), 'utf8') });
    const topology = await plugin.builders.structure.createModel(
      await plugin.builders.structure.parseTrajectory(pdb, 'pdb'),
    );
    const dcd = readFileSync(new URL('protein.dcd', Files));
    const raw = await plugin.builders.data.rawData({ data: new Uint8Array(dcd) });
    const coordinates = await plugin.build().to(raw).apply(CoordinatesFromDcd).commit();
    const model = await plugin
      .build()
      .toRoot()
      .apply(TrajectoryFromModelAndCoordinates, { modelRef: topology.ref, coordinatesRef: coordinates.ref })
      .apply(ModelFromTrajectory, { modelIndex: 0 })
      .commit();
    const structure = await plugin.builders.structure.createStructure(model);
    const structureNow = () => state.cells.get(structure.ref)!.obj!.data as Structure;
    const atom = (i: number) => {
      const s = structureNow();
      return StructureElement.Loci.firstElement(
        StructureElement.Loci(s, [{ unit: s.units[0], indices: [i] as never }]),
      );
    };
    const measured = (await plugin.managers.structure.measurement.addDistance(atom(0), atom(5)))!;
    const lociNow = () =>
      (state.cells.get(measured.selection.ref)!.obj!.data as { loci: StructureElement.Loci }[]).map((e) => e.loci);
    const distance = () => {
      const [a, b] = lociNow().map((l) => StructureElement.Loci.getBoundary(l).sphere.center);
      return Vec3.distance(a, b);
    };
    const before = distance();
    expect(before).toBeGreaterThan(0);

    // the same frames, twice as large
    await plugin
      .build()
      .to(raw)
      .update({ data: scaled(dcd) } as never)
      .commit();
    expect(lociNow().every((l) => l.structure === structureNow())).toBe(true);
    expect(distance()).toBeCloseTo(2 * before, 3);
    plugin.dispose();
  });
});

/** A DCD's coordinates times two: its records of 88 bytes, a 4-byte float for each of the 22 atoms. */
function scaled(file: Uint8Array): Uint8Array {
  const out = new Uint8Array(file);
  const view = new DataView(out.buffer);
  for (let at = 0; at < out.length; ) {
    const size = view.getInt32(at, true);
    if (size === 88)
      for (let i = at + 4; i < at + 4 + size; i += 4) view.setFloat32(i, 2 * view.getFloat32(i, true), true);
    at += size + 8;
  }
  return out;
}
