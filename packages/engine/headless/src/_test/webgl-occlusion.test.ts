/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { readFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import { describe, expect, it } from 'vitest';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { SsaoParams } from '@molstar/graphics/canvas3d/passes/params';

const require = createRequire(import.meta.url);
let glModule: typeof import('gl') | undefined;
try {
  glModule = require('gl') as typeof import('gl');
  if (!glModule(1, 1)) glModule = undefined;
} catch {
  glModule = undefined;
}

/** the images a side, in pixels */
const Size = 128;

/**
 * A structure as `type` (spacefill by default) of `color` without light on black (what the near plane cuts open red:
 * the interiors of atoms, a surface's cap), atoms `sizeFactor` times their radius: `image` draws an image,
 * `setOcclusion` the occlusion (the default one)
 */
async function createScene(
  source: string,
  format: 'mmcif' | 'pdb',
  color: Color,
  sizeFactor: number,
  type: 'spacefill' | 'molecular-surface' = 'spacefill',
) {
  const plugin = await HeadlessPluginContext.create({ gl: glModule! }, DefaultPluginSpec(), {
    width: Size,
    height: Size,
  });
  // disposed here where the scene fails
  try {
    await plugin.init();
    const data = await plugin.builders.data.rawData({ data: source, label: 'structure' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, format);
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    await plugin.builders.structure.representation.addRepresentation(structure, {
      type,
      color: 'uniform',
      colorParams: { value: color },
      typeParams: {
        ignoreLight: true,
        // a mesh is cut open as an impostor is with its cap drawn
        ...(type === 'molecular-surface' ? { solidInterior: true } : { sizeFactor }),
        interior: {
          color: Color(0xff0000),
          colorStrength: 1,
          substance: { metalness: 0, roughness: 1, bumpiness: 0 },
          substanceStrength: 1,
        },
      },
    });
    const canvas = plugin.canvas3d!;
    const { postprocessing } = canvas.props;
    const setOcclusion = (on: boolean) =>
      canvas.setProps({
        camera: { ...canvas.props.camera, mode: 'perspective' },
        // the fog follows the far plane
        cameraFog: { name: 'off', params: {} },
        renderer: { ...canvas.props.renderer, backgroundColor: Color(0x000000) },
        postprocessing: {
          ...postprocessing,
          enabled: true,
          occlusion: on ? { name: 'on', params: PD.getDefaultValues(SsaoParams) } : { name: 'off', params: {} },
          antialiasing: { name: 'off', params: {} },
        },
      });
    setOcclusion(true);
    const pass = plugin.renderer.imagePass;
    pass.setProps({ multiSample: { ...pass.props.multiSample, mode: 'off' } });
    const image = async () => Uint8ClampedArray.from((await plugin.getImageRaw({ width: Size, height: Size })).data);
    // the first image settles the camera
    await image();
    return { plugin, canvas, image, setOcclusion };
  } catch (e) {
    plugin.dispose();
    throw e;
  }
}

// the occlusion's shaders are written twice (GLSL, WGSL): what the WebGPU tests hold of them, of the WebGL ones
describe.skipIf(!glModule)('occlusion on WebGL', () => {
  // 1cbs seen from 20 Å of its center, the near plane 8 Å in front of it (through the atoms)
  it('occludes a surface at the near plane, not what it clips', { tags: ['medium'] }, async () => {
    const source = readFileSync(new URL('../../../../../data/examples/1cbs_updated.cif', import.meta.url), 'utf8');
    const { plugin, canvas, image, setOcclusion } = await createScene(source, 'mmcif', Color(0x00ff00), 1);
    try {
      const { center } = canvas.boundingSphere;
      canvas.camera.setState(
        {
          target: Vec3.clone(center),
          position: Vec3.add(Vec3(), center, Vec3.create(0, 0, 20)),
          up: Vec3.create(0, 1, 0),
        },
        0,
      );
      canvas.camera.setFixedClip({ near: 12, far: 110 });
      const far = await image();
      canvas.camera.setFixedClip({ near: 12, far: 50 });
      const near = await image();
      setOcclusion(false);
      const plain = await image();

      // a depth that packs as the near plane's marker leaves a thin unoccluded line, elsewhere for another far plane
      // (the largest difference 53 of 255 with it, 2 without)
      let max = 0;
      for (let i = 0; i < near.length; ++i) max = Math.max(max, Math.abs(near[i] - far[i]));
      expect(max).toBeLessThan(16);

      // the interiors of clipped atoms (red) are not occluded, the surfaces (green) are
      let interior = 0;
      let occluded = 0;
      let surface = 0;
      let surfaceSum = 0;
      for (let i = 0; i < plain.length; i += 4) {
        if (plain[i] > 40 && plain[i + 1] < plain[i] / 2) {
          ++interior;
          if (Math.abs(near[i] - plain[i]) > 2) ++occluded;
        } else if (plain[i + 1] > 40 && plain[i] < plain[i + 1] / 2) {
          ++surface;
          surfaceSum += plain[i + 1] - near[i + 1];
        }
      }
      expect(interior).toBeGreaterThan(1000);
      expect(surface).toBeGreaterThan(1000);
      // a few pixels; some 1000 with the marker unpacking to a depth off the near plane
      expect(occluded).toBeLessThan(0.05 * interior);
      expect(surfaceSum / surface).toBeGreaterThan(16);
    } finally {
      plugin.dispose();
    }
  });

  // a mesh's cap is drawn farther behind the near plane than an impostor's interior: the depth from which a pixel is
  // what the plane clips follows the projection (`getSsaoNearClipDepth`)
  it('leaves the cap of a clipped surface unoccluded', { tags: ['medium'] }, async () => {
    const source = readFileSync(new URL('../../../../../data/examples/1cbs_updated.cif', import.meta.url), 'utf8');
    const { plugin, canvas, image, setOcclusion } = await createScene(
      source,
      'mmcif',
      Color(0x00ff00),
      1,
      'molecular-surface',
    );
    try {
      const { center } = canvas.boundingSphere;
      canvas.camera.setState(
        {
          target: Vec3.clone(center),
          position: Vec3.add(Vec3(), center, Vec3.create(0, 0, 20)),
          up: Vec3.create(0, 1, 0),
        },
        0,
      );
      canvas.camera.setFixedClip({ near: 12, far: 50 });
      const occluded = await image();
      setOcclusion(false);
      const plain = await image();
      let cap = 0;
      let changed = 0;
      for (let i = 0; i < plain.length; i += 4) {
        if (plain[i] > 40 && plain[i + 1] < plain[i] / 2) {
          ++cap;
          if (Math.abs(occluded[i] - plain[i]) > 2) ++changed;
        }
      }
      expect(cap).toBeGreaterThan(10000);
      // 36 pixels of 14263; 273 with the depth of an impostor's interior
      expect(changed).toBeLessThan(0.005 * cap);
    } finally {
      plugin.dispose();
    }
  });

  // an atom of 3400 Å, seen from 4000 Å at 60° to its normal: 30 Å a pixel, as good as flat
  it('does not occlude a flat surface by itself', { tags: ['medium'] }, async () => {
    const atom = 'ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n';
    const { plugin, canvas, image, setOcclusion } = await createScene(atom, 'pdb', Color(0xffffff), 2000);
    try {
      const radius = 3400;
      const tilt = Math.PI / 3;
      canvas.camera.setState(
        {
          target: Vec3.create(0, 0, radius),
          position: Vec3.create(4000 * Math.sin(tilt), 0, radius + 4000 * Math.cos(tilt)),
          up: Vec3.create(0, 1, 0),
        },
        0,
      );
      canvas.camera.setFixedClip({ near: 200, far: 80000 });
      const occluded = await image();
      setOcclusion(false);
      const plain = await image();
      let surface = 0;
      let sum = 0;
      for (let y = Size / 4; y < (3 * Size) / 4; ++y) {
        for (let x = Size / 4; x < (3 * Size) / 4; ++x) {
          const i = 4 * (y * Size + x);
          if (plain[i] < 250) continue;
          ++surface;
          sum += plain[i] - occluded[i];
        }
      }
      expect(surface).toBeGreaterThan(1000);
      // 25 of 255 without the depth taken to the sample along the pixel's tangent plane
      expect(sum / surface).toBeLessThan(2);
    } finally {
      plugin.dispose();
    }
  });
});
