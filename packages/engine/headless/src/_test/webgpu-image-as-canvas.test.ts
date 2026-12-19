/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Color } from '@molstar/core/util/color';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { DefaultCanvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Size = 64;

// what an image takes of the canvas it is of
describe.skipIf(!WebGPU.module)('an image of a canvas on WebGPU', () => {
  let plugin: HeadlessPluginContext;

  /** an atom at `z` on the view's axis, a structure of its own */
  async function addAtom(z: number, color: Color) {
    const at = z.toFixed(3).padStart(8);
    const pdb = `ATOM      1  CA  ALA A   1       0.000   0.000${at}  1.00  0.00           C\nEND\n`;
    const data = await plugin.builders.data.rawData({ data: pdb, label: 'atom' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    await plugin.builders.structure.representation.addRepresentation(structure, {
      type: 'spacefill',
      color: 'uniform',
      colorParams: { value: color },
    } as never);
  }

  beforeAll(async () => {
    if (!WebGPU.module) return;
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    await plugin.init();
    const multiSample = { ...DefaultCanvas3DParams.multiSample, mode: 'off' as const };
    plugin.renderer.imagePass.setProps({ multiSample });
    // in front, 30 Å from the camera, and behind, 50 Å
    await addAtom(10, Color(0xff0000));
    await addAtom(-10, Color(0x0000ff));
    const canvas = plugin.canvas3d!;
    canvas.commit(true);
    canvas.camera.setState(
      { position: Vec3.create(0, 0, 40), target: Vec3.create(0, 0, 0), up: Vec3.create(0, 1, 0), fov: 0.2 },
      0,
    );
  });
  afterAll(() => plugin?.dispose());

  const image = async () => (await plugin.getImageRaw({ width: Size, height: Size })).data;
  /** the atom drawn at the middle of an image */
  const middle = async () => {
    const data = await image();
    const o = ((Size / 2) * Size + Size / 2) * 4;
    return data[o] > data[o + 2] + 100 ? 'front' : data[o + 2] > data[o] + 100 ? 'behind' : 'none';
  };

  it("is cut by the fixed clip of the canvas's camera, until it is cleared", async () => {
    const { camera } = plugin.canvas3d!;
    for (const mode of ['orthographic', 'perspective'] as const) {
      camera.setState({ mode }, 0);
      expect(await middle(), mode).toBe('front');
      camera.setFixedClip({ near: 40, far: 100 });
      expect(await middle(), mode).toBe('behind');
      camera.setFixedClip({ near: 35, far: 45 });
      expect(await middle(), mode).toBe('none');
      camera.setFixedClip(undefined);
      expect(await middle(), mode).toBe('front');
    }
  });

  it('shows what is marked on the canvas as its marking does, also with no frame drawn since', {
    tags: ['medium'],
  }, async () => {
    const canvas = plugin.canvas3d!;
    const { marking } = canvas.props;
    const unmarked = await image();
    /** the pixels that differ from the unmarked image, and those of a magenta edge (no atom is) */
    const marked = async () => {
      const data = await image();
      let changed = 0;
      let edge = 0;
      for (let i = 0; i < data.length; i += 4) {
        if (Math.abs(data[i] - unmarked[i]) + Math.abs(data[i + 1] - unmarked[i + 1]) > 20) changed += 1;
        if (data[i] > 200 && data[i + 1] < 60 && data[i + 2] > 200) edge += 1;
      }
      return { changed, edge };
    };
    const [{ id }] = canvas.getRenderObjects();
    const loci = canvas.getLoci({ objectId: id, instanceId: 0, groupId: 0 });
    canvas.setProps({ marking: { ...marking, selectEdgeColor: Color(0xff00ff) } });
    canvas.mark(loci, MarkerAction.Select);
    const on = await marked();
    expect(on.changed).toBeGreaterThan(100);
    expect(on.edge).toBeGreaterThan(20);
    // off: tinted as the canvas is, without an edge
    canvas.setProps({ marking: { ...marking, enabled: false } });
    const off = await marked();
    expect(off.changed).toBeGreaterThan(100);
    expect(off.edge).toBe(0);
    canvas.setProps({ marking });
    canvas.mark(loci, MarkerAction.Deselect);
    expect(await marked()).toEqual({ changed: 0, edge: 0 });
  });
});
