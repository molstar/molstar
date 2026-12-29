/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { now } from '@molstar/core/util/now';
import { testBundleDraws } from '@molstar/graphics/gl/webgpu/bundle-draws';
import { testBundleFragDepth } from '@molstar/graphics/gl/webgpu/bundle-frag-depth';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { WebGPU } from './webgpu-module.js';

const Pdb = `${Array.from({ length: 16 }, (_, i) => {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const serial = String(i + 1).padStart(5);
  const residue = String(i + 1).padStart(4);
  const [x, y, z] = [(i % 4) * 2.5, Math.floor(i / 4) * 2.5, 0];
  return `ATOM  ${serial}  CA  ALA A${residue}    ${f(x)}${f(y)}${f(z)}  1.00  0.00           C`;
}).join('\n')}\nEND\n`;

const Size = 64;

/** The chunks replayed by 4 frames of spacefill (sphere impostors, which write `frag_depth`) and the last image */
async function render(fragDepthInBundles?: boolean, drawsInBundles?: boolean) {
  const plugin = await HeadlessPluginContext.create(
    { webgpu: WebGPU.module! },
    DefaultPluginSpec(),
    { width: Size, height: Size },
    { backend: 'webgpu', webgpu: { fragDepthInBundles, drawsInBundles } },
  );
  try {
    await plugin.init();
    const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    await plugin.builders.structure.representation.addRepresentation(structure, { type: 'spacefill' });
    const canvas = plugin.canvas3d!;
    canvas.setProps({ renderer: { ...canvas.props.renderer, drawLists: true } });
    const { stats } = canvas.graphics;
    let time = now();
    const frame = () => {
      canvas.requestDraw();
      canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
    };
    // pipelines (and the probe) settle, then frames record and replay: until a frame skips no draw and leaves nothing
    // pending (a pipeline a later frame starts compiling skips that frame's draws, slower under load)
    const { pending } = canvas.graphics.resources;
    let settledFrames = false;
    for (let i = 0; i < 20; ++i) {
      const skipped = stats.skippedDraws;
      frame();
      const settled = stats.skippedDraws === skipped && pending.isReady();
      await pending.whenReady();
      if (settled) {
        settledFrames = true;
        break;
      }
    }
    // the counted frames skip no draw: one that did (a pipeline compiling late, under load) is counted again once
    // the pipelines are ready, so the count is the frames' own and never the machine's
    let counted = 0;
    let quiet = false;
    for (let attempt = 0; attempt < 10; ++attempt) {
      const replayed = stats.drawLists.replayed;
      const skipped = stats.skippedDraws;
      for (let i = 0; i < 4; ++i) frame();
      counted = stats.drawLists.replayed - replayed;
      quiet = stats.skippedDraws === skipped && pending.isReady();
      if (quiet) break;
      await pending.whenReady();
    }
    // the condition both loops waited for: a failure names it, not a count that differs
    expect(settledFrames, 'frames that skip no draw once the pipelines are ready').toBe(true);
    expect(quiet, 'the counted frames skipped no draw').toBe(true);
    const image = await plugin.getImageRaw({ width: Size, height: Size });
    return { replayed: counted, image: Array.from(image.data) };
  } finally {
    plugin.dispose();
  }
}

// Safari loses the depth a fragment writes in draws replayed from a render bundle (after another pipeline, two or more
// uniform buffers at dynamic offsets): such draws are drawn directly there; and the dynamic offsets after each draw, till
// the bind groups are set again: nothing is recorded there
/** `device` with a bundle's dynamic offsets lost after each draw */
function losingOffsets(device: GPUDevice) {
  const createRenderBundleEncoder = (descriptor: GPURenderBundleEncoderDescriptor) => {
    const encoder = device.createRenderBundleEncoder(descriptor);
    const groups: GPUBindGroup[] = [];
    return {
      setPipeline: (pipeline: GPURenderPipeline) => encoder.setPipeline(pipeline),
      setBindGroup: (index: number, group: GPUBindGroup, offsets: number[]) => {
        groups[index] = group;
        encoder.setBindGroup(index, group, offsets);
      },
      draw: (...args: Parameters<GPURenderBundleEncoder['draw']>) => {
        encoder.draw(...args);
        groups.forEach((group, index) => void encoder.setBindGroup(index, group, [0]));
      },
      finish: () => encoder.finish(),
    };
  };
  return new Proxy(device, {
    get(target, key) {
      if (key === 'createRenderBundleEncoder') return createRenderBundleEncoder;
      const value = Reflect.get(target, key, target);
      return typeof value === 'function' ? value.bind(target) : value;
    },
  });
}

describe.skipIf(!WebGPU.module)('frag_depth in render bundles on WebGPU', () => {
  it('the probes find the depth and every draw kept on Dawn, draws after lost offsets not', async () => {
    // `gpu` kept alive while its device is in use (collecting it crashes Dawn's Node.js bindings)
    const gpu = WebGPU.module!.create([]);
    const adapter = await gpu.requestAdapter();
    const device = await adapter!.requestDevice();
    try {
      expect(await testBundleFragDepth(device)).toBe(true);
      expect(await testBundleDraws(device)).toBe(true);
      expect(await testBundleDraws(losingOffsets(device))).toBe(false);
    } finally {
      device.destroy();
      expect(gpu).toBeDefined();
    }
  });

  // medium: three devices compiling their pipelines
  it(
    'draws writing frag_depth replay where the probe keeps the depth, are drawn directly where not',
    { tags: ['medium'] },
    async () => {
      const probed = await render();
      const kept = await render(true);
      const lost = await render(false);
      expect(probed.replayed).toBe(kept.replayed);
      // the spheres' chunks drawn directly in the frames where the bundles lose their depth, replayed where they keep it
      // (how many: the passes drawing them, not counted here)
      expect(lost.replayed).toBeLessThan(kept.replayed);
      expect(lost.image).toEqual(kept.image);
      expect(probed.image).toEqual(kept.image);
    },
    60_000,
  );

  // medium: two devices compiling their pipelines
  it(
    'nothing is replayed where the bundles lose draws, the image the same',
    { tags: ['medium'] },
    async () => {
      const probed = await render();
      const lost = await render(undefined, false);
      expect(probed.replayed).toBeGreaterThan(0);
      expect(lost.replayed).toBe(0);
      expect(lost.image).toEqual(probed.image);
    },
    60_000,
  );
});
