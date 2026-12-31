/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Trina0224 <5771864+Trina0224@users.noreply.github.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { Color } from '@molstar/core/util/color';
import { now } from '@molstar/core/util/now';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { SmaaParams } from '@molstar/graphics/canvas3d/passes/params';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { createWebGPUPlugin, whenReadyWithin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

/** two chains of a grid of atoms, side by side: an object each, chain A on the left */
const TwoChainsPdb = `${Array.from({ length: 48 }, (_, i) => {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const serial = String(i + 1).padStart(5);
  const chain = i < 24 ? 'A' : 'B';
  const residue = String((i % 24) + 1).padStart(4);
  const [x, y, z] = [(i % 4) * 2.5 + (i < 24 ? 0 : 12), (Math.floor(i / 4) % 6) * 2.5, 0];
  return `ATOM  ${serial}  CA  ALA ${chain}${residue}    ${f(x)}${f(y)}${f(z)}  1.00  0.00           C`;
}).join('\n')}\nEND\n`;

const Size = 64;

/**
 * `pdb`'s atoms of each chain as a structure of its own, with a representation each: an object per chain (a
 * representation's units merge into one)
 */
async function addPerChain(
  plugin: HeadlessPluginContext,
  pdb: string,
  representation: { type: string; typeParams?: { [k: string]: unknown } },
) {
  const lines = pdb.split('\n').filter((l) => l.startsWith('ATOM'));
  for (const chain of [...new Set(lines.map((l) => l[21]))]) {
    const text = `${lines.filter((l) => l[21] === chain).join('\n')}\nEND\n`;
    const data = await plugin.builders.data.rawData({ data: text, label: `chain ${chain}` });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    await plugin.builders.structure.representation.addRepresentation(structure, representation as never);
  }
}

function stubImageData() {
  // Node has no `ImageData` (`readDrawingBuffer` returns one); the setup restores stubbed globals after the file
  if (typeof ImageData === 'undefined') {
    vi.stubGlobal(
      'ImageData',
      class {
        constructor(
          readonly data: Uint8ClampedArray,
          readonly width: number,
          readonly height: number,
        ) {}
      },
    );
  }
}

describe.skipIf(!WebGPU.module)('dimming by the marking pass on WebGPU', () => {
  it('does not leave a bright rim on dimmed silhouettes', { tags: ['medium'] }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    stubImageData();
    try {
      await plugin.init();
      // Small spheres leave some jittered samples only diagonally adjacent to the silhouette.
      await addPerChain(plugin, TwoChainsPdb, { type: 'spacefill', typeParams: { sizeFactor: 0.45 } });
      const canvas = plugin.canvas3d!;
      // Full dimming to the background should hide every pixel of the unmarked chain, including its silhouette.
      const background = Color(0x202020);
      canvas.setProps({
        cameraFog: { name: 'off', params: {} },
        transparentBackground: false,
        renderer: { backgroundColor: background, dimColor: background, colorMarker: true, dimStrength: 0 },
        marking: { enabled: true },
      });
      canvas.commit(true);
      let time = now();
      const tick = () => canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
      // Let the jittered samples settle, then read the unmarked chain, clear of the centre.
      async function right() {
        canvas.requestDraw();
        tick();
        await whenReadyWithin(canvas.graphics, 'a frame');
        canvas.requestDraw();
        for (let i = 0; i < 16; ++i) tick();
        const { data } = await (canvas.graphics as WebGPUContext).readDrawingBuffer();
        const values = [];
        for (let y = 0; y < Size; y++)
          for (let x = Size / 2 + 2; x < Size; x++) {
            const j = 4 * (y * Size + x);
            values.push(Math.max(data[j], data[j + 1], data[j + 2]));
          }
        return values;
      }
      await right();
      const objects = canvas.getRenderObjects().filter((o) => o.state.visible);
      expect(objects).toHaveLength(2);
      canvas.mark(canvas.getLoci({ objectId: objects[0].id, instanceId: 0, groupId: 0 }), MarkerAction.Select);
      for (const mode of ['off', 'temporal'] as const) {
        for (const smaa of [false, true]) {
          canvas.setProps({
            multiSample: { ...canvas.props.multiSample, mode, sampleLevel: 2 },
            postprocessing: {
              ...canvas.props.postprocessing,
              enabled: true,
              antialiasing: smaa
                ? { name: 'smaa', params: PD.getDefaultValues(SmaaParams) }
                : { name: 'off', params: {} },
            },
            renderer: { dimStrength: 0 },
          });
          const before = await right();
          expect(Math.max(...before)).toBeGreaterThan(100);
          for (const dimStrength of [0.5, 1]) {
            canvas.setProps({ renderer: { dimStrength } });
            const after = await right();
            const error = Math.max(
              ...after.map((v, i) => Math.abs(v - (before[i] * (1 - dimStrength) + 32 * dimStrength))),
            );
            expect.soft(error, `mode=${mode}, smaa=${smaa}, strength=${dimStrength}`).toBeLessThanOrEqual(3);
          }
        }
      }
    } finally {
      plugin.dispose();
    }
  });

  // dimming set after the canvas was created reached the marking pass (the frames' props kept the renderer's as created),
  // and transparent unmarked objects are dimmed (the marking depth taken from the scene's opaque depth lacked them)
  it('dims the unmarked transparent chain, the dimming set on the created canvas', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    stubImageData();
    try {
      await plugin.init();
      // as the default preset's water: transparent, less than the marking's threshold for hiding
      await addPerChain(plugin, TwoChainsPdb, {
        type: 'spacefill',
        typeParams: { alpha: 0.6 },
      });
      const canvas = plugin.canvas3d!;
      canvas.setProps({
        multiSample: { ...canvas.props.multiSample, mode: 'off' },
        marking: { ...canvas.props.marking, enabled: true },
        renderer: { ...canvas.props.renderer, colorMarker: true, dimStrength: 0 },
      });
      let time = now();
      const frame = async () => {
        canvas.requestDraw();
        canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
        await whenReadyWithin(canvas.graphics, 'a frame');
        return (await (canvas.graphics as WebGPUContext).readDrawingBuffer()).data;
      };
      canvas.commit(true);
      await frame();
      const objects = canvas.getRenderObjects().filter((o) => o.state.visible);
      expect(objects.length).toBe(2);
      // an atom of chain A selected: chain B unmarked
      canvas.mark(canvas.getLoci({ objectId: objects[0].id, instanceId: 0, groupId: 0 }), MarkerAction.Select);
      for (let i = 0; i < 3; ++i) await frame();
      const undimmed = await frame();

      canvas.setProps({ renderer: { ...canvas.props.renderer, dimColor: 0xffffff, dimStrength: 0.8 } });
      for (let i = 0; i < 3; ++i) await frame();
      const dimmed = await frame();

      /** the mean luminance of the right half (chain B) */
      const right = (pixels: Uint8ClampedArray) => {
        let sum = 0;
        let count = 0;
        for (let y = 0; y < Size; ++y) {
          for (let x = Size / 2; x < Size; ++x) {
            const o = (y * Size + x) * 4;
            sum += 0.299 * pixels[o] + 0.587 * pixels[o + 1] + 0.114 * pixels[o + 2];
            count += 1;
          }
        }
        return sum / count;
      };
      // toward the white dim color
      expect(right(dimmed)).toBeGreaterThan(right(undimmed) + 10);
    } finally {
      plugin.dispose();
    }
  }, 60_000);
});
