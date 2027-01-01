/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag medium

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Color } from '@molstar/core/util/color';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { PostprocessingParams } from '@molstar/graphics/canvas3d/passes/postprocessing';
import { ClipGhostParams } from '@molstar/graphics/canvas3d/passes/clip-ghost';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import {
  type Case,
  TileTarget,
  clipThrough,
  compare,
  createTiledPlugin,
  Measure,
  multiScaleOn,
  on,
  Plain,
  testCases,
} from './image-tiles-cases.js';
import { WebGPU } from './webgpu-module.js';

const Cases: Case[] = [
  { name: 'no effects' },
  { name: 'no effects, orthographic', orthographic: true },
  {
    name: 'occlusion',
    postprocessing: on('occlusion'),
    // its near samples (the full depth, finer than the context) within the overlap: tiles of 256
    size: [480, 256],
    levels: [2, "past the tile its samples read the context's levels, sampled at its texels' centers"],
  },
  {
    // its reach (its distance projected, its blur) within the overlap: what differs is keyed to the tile
    name: 'occlusion, small radius',
    postprocessing: on('occlusion', { distance: 2, blurReach: 0.015 }),
  },
  {
    // a quarter of the resolution: its texels four frame pixels, the tiles aligned to them
    name: 'occlusion, small radius, quarter scale',
    postprocessing: on('occlusion', { distance: 2, blurReach: 0.015, resolutionScale: 0.25 }),
  },
  {
    // a side no multiple of a texel (58.5 at a quarter): the frame's last texel in part, each `1 / scale` pixels
    name: 'occlusion, small radius, quarter scale, odd size',
    postprocessing: on('occlusion', { distance: 2, blurReach: 0.015, resolutionScale: 0.25 }),
    size: [234, TileTarget],
  },
  {
    // a direct volume at a quarter of the resolution, a side no multiple of a texel (58.5): its texels the frame's,
    // the last in part, upsampled by the frame's grid
    name: 'direct volume, quarter scale, odd size',
    repr: { type: 'gaussian-volume', typeParams: {} },
    image: { volumeResolutionScale: 0.25 },
    size: [234, TileTarget],
  },
  {
    // the ghost of a spacefill's half a plane removes over the rest, at a quarter of the resolution, a side no
    // multiple of a texel (58.5)
    name: 'clip ghost, quarter scale, odd size',
    repr: { type: 'spacefill', typeParams: (center) => ({ clip: clipThrough(center) }) },
    image: { clipGhost: { name: 'on', params: { ...PD.getDefaultValues(ClipGhostParams), resolution: 0.25 } } },
    size: [234, TileTarget],
  },
  {
    // at most the CSS pixels' resolution, a power of two: 0.5 (not 2/3)
    name: 'occlusion, small radius, pixel ratio 1.5',
    postprocessing: on('occlusion', { distance: 2, blurReach: 0.015 }),
    pixelRatio: 1.5,
  },
  {
    name: 'occlusion, multi-scale',
    // its levels' cells past the tile from the frame's context's pyramid
    postprocessing: on('occlusion', { multiScale: multiScaleOn() }),
  },
  {
    // its reach within the overlap asked for (what a tile can overlap: no context), at full resolution its far samples
    // up to the eighth (cells of 8 pixels past the tiles' grid of 1): every level the tile's own, its cells the frame's
    // at any offset. Its levels' far end `reach` frame heights (spacing 1, pixel ratio 0.5: not the window's least,
    // 2^(spacing + 2) times the near end); orthographic (a perspective's samples nearer the camera reach farther)
    name: 'occlusion, multi-scale, within the overlap',
    postprocessing: on('occlusion', { resolutionScale: 1, multiScale: multiScaleOn({ spacing: 1, reach: 0.3 }) }),
    pixelRatio: 0.5,
    orthographic: true,
    size: [512, 448],
    overlap: 168,
    exact: true,
  },
  {
    // its levels' far end past `reach` frame heights (the window's least, 2^(spacing + 2) times the near end) and a
    // sample nearer the camera farther on screen: its reach counted by both (`getMultiScaleReach`), past the overlap
    // asked for (what a tile can overlap, past `reach` frame heights) the frame's context (cut there: seams)
    name: 'occlusion, multi-scale, perspective, an overlap past its stated reach',
    postprocessing: on('occlusion', { resolutionScale: 1, multiScale: multiScaleOn({ reach: 0.25 }) }),
    size: [512, 384],
    overlap: 144,
  },
  { name: 'shadow', postprocessing: on('shadow') },
  // long rays, many steps: shadows reach a tile's edge, where the fade is the frame's (`uFrameBounds`)
  { name: 'shadow, long', postprocessing: on('shadow', { steps: 16, maxDistance: 12 }) },
  {
    // short rays (31 px at the near plane) past the overlap's budget (an eighth of the target, 16) but within what a
    // tile can overlap (48): past the tile they read the frame's context's depth, at the budget's overlap
    name: 'shadow, past the budget',
    postprocessing: on('shadow', { steps: 16, maxDistance: 0.25 }),
    line: [8, "a ray's hit tested against the context's coarser depth, along a shadow's edge"],
  },
  {
    // rays far past the overlap: past the tile they read the frame's context's depth
    name: 'shadow, past the tile',
    postprocessing: on('shadow', { steps: 32, maxDistance: 40 }),
    line: [8, "a ray's hit tested against the context's coarser depth, along a shadow's edge"],
  },
  { name: 'outline', postprocessing: on('outline') },
  { name: 'outline, pixel ratio 2', postprocessing: on('outline'), pixelRatio: 2 },
  {
    name: 'fxaa',
    postprocessing: {
      antialiasing: {
        name: 'fxaa',
        params: PD.getDefaultValues((PostprocessingParams.antialiasing as PD.Mapped<any>).map('fxaa').params),
      },
    },
  },
  { name: 'sharpening', postprocessing: on('sharpening') },
  {
    name: 'points, size attenuation',
    // sized by the frame's height (`uFrameRect`), not the tile's
    repr: { type: 'point', typeParams: { pointSizeUnit: 'angstrom', sizeFactor: 6 } },
  },
  {
    name: 'lines, size attenuation',
    repr: { type: 'line', typeParams: { lineSizeUnit: 'angstrom', sizeFactor: 6 } },
  },
  {
    // its dither in the frame's pixels: without, about 36k pixels a level off
    name: 'horizontal gradient',
    postprocessing: { background: { variant: { name: 'horizontalGradient', params: {} } } as any },
    exact: true,
  },
  {
    name: 'radial gradient',
    postprocessing: { background: { variant: { name: 'radialGradient', params: {} } } as any },
    exact: true,
  },
  { name: 'depth of field', postprocessing: on('dof') },
  {
    // its chain's levels the frame's (`Camera.getFrame`), its output dithered at the frame's pixels; its reach (61 px,
    // an upper bound) past the overlap's cap (48): its coarser levels the frame's (`getBloomTileLevels`)
    name: 'bloom',
    postprocessing: on('bloom', { mode: 'luminosity', threshold: 0 }),
  },
  {
    // emitters on black at its largest reach (a quarter of the height), far past the overlap: its coarser levels the
    // frame's, from the level a first pass over the tiles gathers
    name: 'bloom, emissive, largest reach',
    size: [480, 256],
    background: 0x000000,
    repr: { type: 'ball-and-stick', typeParams: { emissive: 1, sizeFactor: 0.1 } },
    postprocessing: on('bloom', { mode: 'emissive', strength: 2, reach: 0.25 }),
  },
  {
    // emitters on black, their cells (32 pixels at this radius) the frame's in every tile, halved from the frame's
    // grid: targets of 512, its reach within the overlap
    name: 'glow light',
    size: [720, 384],
    background: 0x000000,
    repr: { type: 'ball-and-stick', typeParams: { emissive: 1, sizeFactor: 0.1 } },
    postprocessing: on('glowLight', { intensity: 2, radius: 2 }),
  },
  // the guard band: the tiles on the frame's edges render past it as the whole image does
  {
    name: 'occlusion, guard band',
    postprocessing: on('occlusion'),
    size: [480, 256],
    guardBand: true,
    levels: [2, "past the tile its samples read the context's levels, sampled at its texels' centers"],
    line: [6, "a far sample past the tile reads the context's coarser level: blobs of a few pixels, two on a row"],
  },
  {
    name: 'shadow, past the tile, guard band',
    postprocessing: on('shadow', { steps: 32, maxDistance: 40 }),
    line: [8, "a ray's hit tested against the context's coarser depth, along a shadow's edge"],
    guardBand: true,
  },
  { name: 'outline, guard band', postprocessing: on('outline'), guardBand: true },
  { name: 'depth of field, guard band', postprocessing: on('dof'), guardBand: true },
  {
    // its frame's levels cover the band: the tiles on the frame's edges gather its part; the band (60, an eighth) in
    // bloom's period no coarser than it rounded up to a power of two (64); targets of 512 (the frame and its band past
    // one)
    name: 'bloom, emissive, largest reach, guard band',
    size: [480, 512],
    background: 0x000000,
    repr: { type: 'ball-and-stick', typeParams: { emissive: 1, sizeFactor: 0.1 } },
    postprocessing: on('bloom', { mode: 'emissive', strength: 2, reach: 0.25 }),
    guardBand: true,
    line: [8, "a silhouette pixel flipping under the tile's projection glows: a blob of a few pixels"],
  },
  {
    // its reach (two levels) within the overlap
    name: 'bloom, short reach',
    postprocessing: on('bloom', { mode: 'luminosity', threshold: 0, reach: 0.02 }),
  },
];

describe.skipIf(!WebGPU.module)('a tiled image equals the whole frame (WebGPU)', () => {
  let plugin: HeadlessPluginContext;
  beforeAll(async () => {
    plugin = await createTiledPlugin();
  }, 120_000);
  afterAll(() => {
    plugin?.canvas3d?.graphics.setPixelScale(1);
    plugin?.dispose();
  });

  testCases(() => plugin, Cases);

  // the guard band (`ImageParams.guardBand`): a whole image of `Edge`² zoomed in (1CBS past every edge) with its band on
  // as the middle of a frame `Band` pixels larger a side at the same pixels an Å, closer than with it off; the band at
  // most an eighth of the frame (`ImageTiles.maxGuard`: 60), the sizes in heights of the frame scaled to its pixels. Not
  // bloom: its levels by the frame's height
  const Edge = 480;
  const Band = 120;
  const auto = { name: 'auto', params: {} } as const;
  const off = { name: 'off', params: {} } as const;
  // `most`: the pixels off by more than 8 levels with the band on (what reaches past it; without: 733, 25466, 13, 103; the
  // occlusion's with it: 1);
  // depth of field a few: a software adapter (CI's) draws one pixel of its blur otherwise
  const Edges = [
    { name: 'occlusion', postprocessing: on('occlusion'), most: 20 },
    { name: 'shadow', postprocessing: on('shadow', { steps: 32, maxDistance: 20 }), most: 8000 },
    { name: 'outline', postprocessing: on('outline'), most: 0 },
    { name: 'depth of field', postprocessing: on('dof'), most: 4 },
  ];
  const sized = <T extends { name: 'on'; params: object }>(v: T, params: Partial<T['params']>) => ({
    ...v,
    params: { ...v.params, ...params },
  });
  for (const e of Edges) {
    it(`${e.name} past the frame's edge reads its guard band`, async () => {
      const canvas = plugin.canvas3d!;
      const pass = plugin.renderer.imagePass;
      const camera = canvas.camera.getSnapshot();
      try {
        canvas.graphics.setPixelScale(1);
        canvas.camera.setState({ mode: 'perspective' });
        canvas.setProps({ renderer: { ...canvas.props.renderer, backgroundColor: Color(0xffffff) } });
        const { position, target } = canvas.camera.state;
        canvas.camera.setState({ position: Vec3.lerp(Vec3(), target, position, 0.22) });
        canvas.commit(true);
        // `k`: the sizes in heights of the frame (the outlines' width and depth gap, the blurs' reach) scaled to the
        // same pixels in a frame `1 / k` as high
        const props = (guardBand: typeof auto | typeof off, k = 1) => {
          const pp = PD.merge(PostprocessingParams, pass.props.postprocessing, { ...Plain, ...e.postprocessing });
          return {
            multiSample: { ...pass.props.multiSample, mode: 'off' as const },
            postprocessing: {
              ...pp,
              outline:
                pp.outline.name === 'on'
                  ? sized(pp.outline, { width: pp.outline.params.width * k, depthGap: pp.outline.params.depthGap * k })
                  : pp.outline,
              dof: pp.dof.name === 'on' ? sized(pp.dof, { blurReach: pp.dof.params.blurReach * k }) : pp.dof,
              occlusion:
                pp.occlusion.name === 'on'
                  ? sized(pp.occlusion, { blurReach: pp.occlusion.params.blurReach * k })
                  : pp.occlusion,
            },
            illumination: { ...pass.props.illumination, enabled: false },
            guardBand,
          };
        };
        pass.setProps(props(off));
        await pass.updateBackground();
        const plain = await pass.getPixels(SyncRuntimeContext, Edge, Edge);
        pass.setProps(props(auto));
        const whole = await pass.getPixels(SyncRuntimeContext, Edge, Edge);
        expect(whole.grid.band).toBeGreaterThan(0);
        // the same focal length in pixels: the field of view of the larger frame
        const { fov } = canvas.camera.state;
        canvas.camera.setState({ fov: 2 * Math.atan((Math.tan(fov / 2) * (Edge + 2 * Band)) / Edge) });
        canvas.commit(true);
        pass.setProps(props(auto, Edge / (Edge + 2 * Band)));
        const region = { x: Band, y: Band, width: Edge, height: Edge };
        const larger = await pass.getPixels(SyncRuntimeContext, Edge + 2 * Band, Edge + 2 * Band, { region });
        const d = compare(whole.data, larger.data, Edge, 8);
        const without = compare(plain.data, larger.data, Edge, 8);
        if (Measure)
          process.stderr.write(`edges ${e.name}: ${JSON.stringify({ band: whole.grid.band, ...d, without })}
`);
        expect(d.pixels, JSON.stringify(d)).toBeLessThanOrEqual(e.most);
        expect(d.pixels, JSON.stringify({ d, without })).toBeLessThan(without.pixels);
      } finally {
        pass.setProps({ guardBand: off });
        canvas.camera.setState(camera);
        canvas.commit(true);
      }
    });
  }
});
