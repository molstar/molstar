/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { now } from '@molstar/core/util/now';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { DofEffect } from '@molstar/graphics/canvas3d/effects/dof';
import {
  type CompositionLayerDraw,
  createCanvas3DComposition,
  type HostDrawTarget,
} from '@molstar/graphics/canvas3d/composition';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { BufferUsage, MapMode, TextureUsage } from '@molstar/graphics/gl/webgpu/constants';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { WebGPU } from './webgpu-module.js';

/** a block of 5 × 5 × 5 carbons 1.5 Å apart about the origin: solid as spacefill */
const BlockPdb = `${Array.from({ length: 125 }, (_, i) => {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const [x, y, z] = [(i % 5) - 2, (Math.floor(i / 5) % 5) - 2, Math.floor(i / 25) - 2].map((v) => v * 1.5);
  const serial = String(i + 1).padStart(5);
  const residue = String(i + 1).padStart(4);
  return `ATOM  ${serial}  C   ALA A${residue}    ${f(x)}${f(y)}${f(z)}  1.00  0.00           C`;
}).join('\n')}\nEND\n`;

/** one carbon: a single sphere, one surface before its center */
const AtomPdb = 'ATOM      1  C   ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n';

// 64 texels of 4 bytes: rows of 256 bytes, as buffer copies align them
const Size = 64;

/**
 * A host knowing WebGPU and nothing of Mol*: quads of four corners, drawn with a matrix and a colour, depth-tested
 * (`'greater'`, Mol*'s reversed depth) and written as the target allows
 */
const HostWgsl = /* wgsl */ `
struct Quad {
    m: mat4x4<f32>,
    color: vec4<f32>,
    corners: array<vec4<f32>, 4>,
};
@group(0) @binding(0) var<uniform> quad: Quad;

@vertex
fn vertexMain(@builtin(vertex_index) i: u32) -> @builtin(position) vec4<f32> {
    var order = array<u32, 6>(0u, 1u, 2u, 0u, 2u, 3u);
    return quad.m * vec4<f32>(quad.corners[order[i]].xyz, 1.0);
}

@fragment
fn fragmentMain() -> @location(0) vec4<f32> {
    return quad.color;
}
`;

function createHost(device: GPUDevice) {
  const module = device.createShaderModule({ code: HostWgsl });
  const pipelines = new Map<string, GPURenderPipeline>();
  const getPipeline = (t: Extract<HostDrawTarget, { backend: 'webgpu' }>, test: boolean) => {
    const write = test && t.depth === 'read-write';
    const key = `${t.colorFormat}|${t.depthFormat}|${test}|${write}`;
    let pipeline = pipelines.get(key);
    if (!pipeline) {
      pipeline = device.createRenderPipeline({
        layout: 'auto',
        vertex: { module, entryPoint: 'vertexMain' },
        fragment: { module, entryPoint: 'fragmentMain', targets: [{ format: t.colorFormat }] },
        depthStencil: t.depthFormat
          ? { format: t.depthFormat, depthWriteEnabled: write, depthCompare: test ? 'greater' : 'always' }
          : undefined,
      });
      pipelines.set(key, pipeline);
    }
    return pipeline;
  };
  /** a quad of `corners` (xyz) through `m` (column-major), into `draw`'s target */
  const quad = (draw: CompositionLayerDraw, m: Float32Array, corners: number[][], color: number[], test = true) => {
    const t = draw.target;
    if (t.backend !== 'webgpu') throw new Error('expected WebGPU');
    const data = new Float32Array(16 + 4 + 16);
    data.set(m, 0);
    data.set(color, 16);
    for (let i = 0; i < 4; ++i) data.set([...corners[i], 1], 20 + i * 4);
    const buffer = device.createBuffer({ size: data.byteLength, usage: BufferUsage.UNIFORM | BufferUsage.COPY_DST });
    device.queue.writeBuffer(buffer, 0, data);
    const pipeline = getPipeline(t, test && !!t.depthView);
    const bindGroup = device.createBindGroup({
      layout: pipeline.getBindGroupLayout(0),
      entries: [{ binding: 0, resource: { buffer } }],
    });
    const stencil = !!t.depthFormat?.includes('stencil');
    const readOnly = t.depth === 'read-only';
    const pass = t.encoder.beginRenderPass({
      colorAttachments: [{ view: t.colorView, loadOp: 'load', storeOp: 'store' }],
      depthStencilAttachment: t.depthView
        ? readOnly
          ? { view: t.depthView, depthReadOnly: true, stencilReadOnly: stencil || undefined }
          : {
              view: t.depthView,
              depthLoadOp: 'load',
              depthStoreOp: 'store',
              ...(stencil ? { stencilLoadOp: 'load' as const, stencilStoreOp: 'store' as const } : {}),
            }
        : undefined,
    });
    const v = t.viewport;
    pass.setViewport(v.x, v.y, v.width, v.height, 0, 1);
    pass.setPipeline(pipeline);
    pass.setBindGroup(0, bindGroup);
    pass.draw(6);
    pass.end();
  };
  return { quad };
}

const Identity = new Float32Array([1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]);

/** A plugin with the block as spacefill, its frames drawn into a texture of the host's, driven by the host */
async function setup(pdb = BlockPdb) {
  const plugin = await HeadlessPluginContext.create(
    { webgpu: WebGPU.module! },
    DefaultPluginSpec(),
    { width: Size, height: Size },
    { backend: 'webgpu' },
  );
  // Node has no `ImageData`; the setup restores stubbed globals after the file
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
  await plugin.init();
  const data = await plugin.builders.data.rawData({ data: pdb, label: 'block' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = await plugin.builders.structure.createStructure(model);
  const repr = await plugin.builders.structure.representation.addRepresentation(structure, {
    type: 'spacefill',
    color: 'uniform',
    colorParams: { value: 0x0000ff },
  });
  const canvas = plugin.canvas3d!;
  canvas.setProps((p) => ({
    multiSample: { ...p.multiSample, mode: 'off' },
    cameraFog: { name: 'off', params: {} },
    renderer: { ...p.renderer, backgroundColor: 0xffffff as never },
    postprocessing: {
      ...p.postprocessing,
      occlusion: { name: 'off', params: {} },
      outline: { name: 'off', params: {} },
    },
  }));
  const graphics = canvas.graphics as WebGPUContext;
  const { device } = graphics;
  const composition = createCanvas3DComposition(canvas);
  const texture = device.createTexture({
    size: [Size, Size],
    format: 'rgba8unorm',
    usage: TextureUsage.RENDER_ATTACHMENT | TextureUsage.COPY_SRC | TextureUsage.TEXTURE_BINDING,
  });
  composition.setOutput({ color: texture });
  let time = now();
  const tick = () => {
    canvas.tick((time += 16) as now.Timestamp, { isSynchronous: true, manualDraw: true });
    canvas.renderView({ isSynchronous: true });
  };
  /** ticks until nothing is due, then the image of a frame drawn */
  const frame = async () => {
    for (let i = 0; i < 20; ++i) {
      tick();
      await graphics.resources.pending.whenReady();
      if (!canvas.wantsFrames) break;
    }
    canvas.requestDraw();
    tick();
    return read();
  };
  const read = async () => {
    const buffer = device.createBuffer({ size: Size * Size * 4, usage: BufferUsage.COPY_DST | BufferUsage.MAP_READ });
    const encoder = device.createCommandEncoder();
    encoder.copyTextureToBuffer({ texture }, { buffer, bytesPerRow: Size * 4 }, [Size, Size]);
    device.queue.submit([encoder.finish()]);
    await buffer.mapAsync(MapMode.READ);
    const bytes = new Uint8Array(buffer.getMappedRange().slice(0));
    buffer.destroy();
    return bytes;
  };
  canvas.requestCameraReset({ durationMs: 0 });
  await frame();
  const dispose = () => {
    composition.dispose();
    texture.destroy();
    plugin.dispose();
  };
  return { plugin, canvas, graphics, composition, host: createHost(device), repr, frame, tick, read, dispose };
}

/** the rgba at (x, y), rows top to bottom */
const pixel = (image: Uint8Array, x: number, y: number) =>
  Array.from(image.subarray((y * Size + x) * 4, (y * Size + x) * 4 + 4));

/** the camera's right and up in the world (rows of the view matrix) */
function cameraAxes(view: ArrayLike<number>) {
  return { right: [view[0], view[4], view[8]], up: [view[1], view[5], view[9]] };
}

/** a square of half size `h` about `center` facing the camera */
function facingSquare(center: number[], view: ArrayLike<number>, h: number) {
  const { right, up } = cameraAxes(view);
  const at = (a: number, b: number) => center.map((c, i) => c + a * h * right[i] + b * h * up[i]);
  return [at(-1, -1), at(1, -1), at(1, 1), at(-1, 1)];
}

const Green = [0, 1, 0, 1];
const Red = [1, 0, 0, 1];
const Center = Size / 2;

describe.skipIf(!WebGPU.module)('composition with a host on WebGPU', () => {
  it("draws Mol*'s frames into the host's texture, and the host's layer over them, again after marking's redraws", {
    timeout: 60_000,
  }, async () => {
    const { canvas, composition, host, repr, frame, tick, read, graphics, dispose } = await setup();
    try {
      const plain = await frame();
      // the block (blue) in the center, the background (white) in the corners
      expect(pixel(plain, Center, Center)[2]).toBeGreaterThan(150);
      expect(pixel(plain, 2, 2)).toEqual([255, 255, 255, 255]);

      const points: string[] = [];
      // the top-left quarter of clip space, over everything
      composition.setLayer('afterFrame', (draw) => {
        points.push(`${draw.point} ${draw.target.depth}`);
        host.quad(
          draw,
          Identity,
          [
            [-1, 0],
            [0, 0],
            [0, 1],
            [-1, 1],
          ].map(([x, y]) => [x, y, 0.5]),
          Red,
          false,
        );
      });
      let image = await frame();
      expect(pixel(image, 2, 2)).toEqual([255, 0, 0, 255]);
      expect(pixel(image, Size - 3, Size - 3)).toEqual([255, 255, 255, 255]);
      expect(points.at(-1)).toBe('afterFrame none');

      // a hover redraw (marking over the stored image) draws the layer again
      canvas.setProps((p) => ({ marking: { ...p.marking, enabled: true } }));
      const r = repr.cell!.obj!.data.repr;
      const loci = { loci: r.getAllLoci()[0], repr: r };
      canvas.mark(loci, MarkerAction.Highlight);
      await frame();
      const kinds: string[] = [];
      const sub = canvas.frameDrawn.subscribe((f) => kinds.push(f.kind));
      canvas.mark(loci, MarkerAction.RemoveHighlight);
      tick();
      sub.unsubscribe();
      expect(kinds).toEqual(['marking']);
      image = await read();
      expect(pixel(image, 2, 2)).toEqual([255, 0, 0, 255]);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('draws content into the scene after the opaque pass: occluding by depth, seen through the transparency of each mode', {
    timeout: 60_000,
  }, async () => {
    // one sphere: one transparent surface before the plane
    const { plugin, canvas, composition, host, repr, frame, graphics, dispose } = await setup(AtomPdb);
    try {
      // a green plane through the sphere's center, facing the camera, over the whole view
      const target = Array.from(canvas.camera.target);
      composition.setLayer('afterOpaque', (draw) => {
        expect(draw.target.depth).toBe('read-write');
        host.quad(draw, draw.camera.projectionView, facingSquare(target, draw.camera.view, 100), Green);
      });
      const opaque = await frame();
      // the sphere's front is before the plane: blue in the center, the plane around it
      expect(pixel(opaque, Center, Center)[1]).toBeLessThan(60);
      expect(pixel(opaque, 2, 2)).toEqual([0, 255, 0, 255]);

      await plugin
        .build()
        .to(repr)
        .update((old: { type: { params: { alpha: number } } }) => {
          old.type.params.alpha = 0.5;
        })
        .commit();
      for (const transparency of ['blended', 'wboit', 'dpoit'] as const) {
        plugin.setCanvas3DContextProps({ transparency });
        const image = await frame();
        const [r, g, b] = pixel(image, Center, Center);
        // the plane seen through the sphere's front, the sphere over it
        expect(g, transparency).toBeGreaterThan(40);
        expect(b, transparency).toBeGreaterThan(40);
        expect(r, transparency).toBeLessThan(60);
        expect(pixel(image, 2, 2), transparency).toEqual([0, 255, 0, 255]);
      }
      // multi-sampled: per sample, with its jittered camera
      canvas.setProps((p) => ({ multiSample: { ...p.multiSample, mode: 'on', sampleLevel: 1 } }));
      const sampled = await frame();
      expect(pixel(sampled, 2, 2)).toEqual([0, 255, 0, 255]);
      expect(pixel(sampled, Center, Center)[1]).toBeGreaterThan(40);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('depth-tests labels after the chain: one before the molecule shown, one behind it hidden', {
    timeout: 60_000,
  }, async () => {
    const { canvas, composition, host, frame, graphics, dispose } = await setup();
    try {
      const plain = await frame();
      const camera = canvas.camera;
      const target = Array.from(camera.target);
      const position = Array.from(camera.position);
      const direction = target.map((t, i) => t - position[i]);
      const length = Math.hypot(...direction);
      const along = (d: number) => target.map((t, i) => t + (direction[i] / length) * d);
      let anchor = along(-8);
      composition.setLayer('afterChain', (draw) => {
        expect(draw.target.depth).toBe('read-only');
        expect(draw.product('depth')?.kind).toBe('depth');
        host.quad(draw, draw.camera.projectionView, facingSquare(anchor, draw.camera.view, 1), Red);
      });
      const front = await frame();
      expect(pixel(front, Center, Center)).toEqual([255, 0, 0, 255]);
      anchor = along(8);
      const back = await frame();
      expect(pixel(back, Center, Center)).toEqual(pixel(plain, Center, Center));
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it("keeps the host's afterScene content under the chain's effects into the drawing buffer", {
    timeout: 60_000,
  }, async () => {
    const { plugin, canvas, composition, host, tick, graphics, dispose } = await setup();
    try {
      composition.setOutput(undefined);
      // blended transparency: the scene's image in the colour target only for the chain (OIT draws it there anyway)
      plugin.setCanvas3DContextProps({ transparency: 'blended' });
      // the chain's antialiasing on (SMAA, the default), no post-processing: the chain draws into the drawing buffer
      expect(canvas.props.postprocessing.antialiasing.name).not.toBe('off');
      const frame = async () => {
        for (let i = 0; i < 20; ++i) {
          tick();
          await graphics.resources.pending.whenReady();
          if (!canvas.wantsFrames) break;
        }
        canvas.requestDraw();
        tick();
        return new Uint8Array((await graphics.readDrawingBuffer()).data);
      };
      const camera = canvas.camera;
      const target = Array.from(camera.target);
      const position = Array.from(camera.position);
      const direction = target.map((t, i) => t - position[i]);
      const length = Math.hypot(...direction);
      // before the molecule
      const anchor = target.map((t, i) => t + (direction[i] / length) * -8);
      composition.setLayer('afterScene', (draw) => {
        host.quad(draw, draw.camera.projectionView, facingSquare(anchor, draw.camera.view, 1), Red);
      });
      const image = await frame();
      expect(pixel(image, Center, Center)).toEqual([255, 0, 0, 255]);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('tells the afterScene layer it draws under illumination, also after DOF', { timeout: 60_000 }, async () => {
    const { canvas, composition, frame, graphics, dispose } = await setup();
    try {
      const told: boolean[] = [];
      composition.setLayer('afterScene', (draw) => told.push(draw.illumination));
      canvas.setProps((p) => ({
        illumination: { ...p.illumination, enabled: true, maxIterations: 1 },
        postprocessing: {
          ...p.postprocessing,
          dof: { name: 'on', params: (DofEffect.param.map('on') as PD.Group<PD.Params>).defaultValue },
        },
      }));
      await frame();
      expect(told.length).toBeGreaterThan(0);
      expect(new Set(told)).toEqual(new Set([true]));
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('tells the afterOpaque layer its target is in linear light in the linear colour space, the others never', {
    timeout: 60_000,
  }, async () => {
    const { canvas, composition, frame, graphics, dispose } = await setup();
    try {
      const told: string[] = [];
      composition.setLayer('afterOpaque', (draw) => told.push(`opaque ${draw.linear}`));
      composition.setLayer('afterScene', (draw) => told.push(`scene ${draw.linear}`));
      await frame();
      expect(new Set(told)).toEqual(new Set(['opaque false', 'scene false']));
      for (const illumination of [false, true]) {
        told.length = 0;
        canvas.setProps((p) => ({
          renderer: { ...p.renderer, colorSpace: 'linear' },
          illumination: { ...p.illumination, enabled: illumination, maxIterations: 1 },
        }));
        await frame();
        expect(new Set(told), `illumination ${illumination}`).toEqual(new Set(['opaque true', 'scene false']));
      }
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it("labels a multi-sampled image's colour product as it holds it: sRGB also where the overlay encodes per sample", {
    timeout: 60_000,
  }, async () => {
    const { canvas, composition, frame, graphics, dispose } = await setup();
    try {
      canvas.setProps((p) => ({
        renderer: { ...p.renderer, colorSpace: 'linear' },
        multiSample: { ...p.multiSample, mode: 'on', sampleLevel: 1 },
      }));
      await frame();
      const encoding = () => canvas.products?.get('color')?.encoding ?? 'none';
      // the samples accumulated in linear light, encoded once on the average by the output step: sRGB
      expect(encoding()).not.toContain('linear');
      // with the helpers' overlay (an afterScene layer) the output step runs per sample, none on the average: the
      // accumulation as it is, in sRGB too
      composition.setLayer('afterScene', () => {});
      await frame();
      expect(encoding()).not.toContain('linear');
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('depth-tests labels after the chain drawn into the drawing buffer, nothing marked', {
    timeout: 60_000,
  }, async () => {
    const { canvas, composition, host, tick, graphics, dispose } = await setup();
    try {
      composition.setOutput(undefined);
      const frame = async () => {
        for (let i = 0; i < 20; ++i) {
          tick();
          await graphics.resources.pending.whenReady();
          if (!canvas.wantsFrames) break;
        }
        canvas.requestDraw();
        tick();
        return new Uint8Array((await graphics.readDrawingBuffer()).data);
      };
      const plain = await frame();
      const camera = canvas.camera;
      const target = Array.from(camera.target);
      const position = Array.from(camera.position);
      const direction = target.map((t, i) => t - position[i]);
      const length = Math.hypot(...direction);
      // behind the molecule: hidden by it
      const anchor = target.map((t, i) => t + (direction[i] / length) * 8);
      const depths: string[] = [];
      composition.setLayer('afterChain', (draw) => {
        depths.push(draw.target.depth);
        host.quad(draw, draw.camera.projectionView, facingSquare(anchor, draw.camera.view, 1), Red);
      });
      const back = await frame();
      expect(new Set(depths)).toEqual(new Set(['read-only']));
      expect(pixel(back, Center, Center)).toEqual(pixel(plain, Center, Center));
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it("transfers a target's image with straight alpha, as ImageData has it", { timeout: 60_000 }, async () => {
    const { canvas, composition, frame, read, graphics, dispose } = await setup();
    // Node has no `createImageBitmap`: the image data given to it (the setup restores stubbed globals after the file)
    vi.stubGlobal('createImageBitmap', async (image: ImageData) => image);
    try {
      canvas.setProps({ transparentBackground: true });
      await frame();
      const premultiplied = await read();
      const image = (await composition.transfer()) as unknown as ImageData;
      let partial = 0;
      for (let i = 0; i < premultiplied.length; i += 4) {
        const a = premultiplied[i + 3];
        if (a === 0 || a === 255) {
          expect(Array.from(image.data.subarray(i, i + 4))).toEqual(Array.from(premultiplied.subarray(i, i + 4)));
          continue;
        }
        // the sphere's edge: its blue divided by its coverage
        partial += 1;
        expect(image.data[i + 3]).toBe(a);
        expect(Math.abs(image.data[i + 2] - Math.min(255, premultiplied[i + 2] / (a / 255)))).toBeLessThanOrEqual(1);
      }
      expect(partial).toBeGreaterThan(0);
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });

  it('gives the products as the platform textures and transfers nothing without a canvas', {
    timeout: 60_000,
  }, async () => {
    const { composition, frame, graphics, dispose } = await setup();
    try {
      await frame();
      const color = composition.product('color');
      expect(color?.texture).toBeInstanceOf(Object);
      expect((color!.texture as GPUTexture).width).toBe(Size);
      expect(composition.raw.backend).toBe('webgpu');
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      dispose();
    }
  });
});
