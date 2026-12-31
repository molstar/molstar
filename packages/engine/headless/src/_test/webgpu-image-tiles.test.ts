/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag medium

import { readFileSync } from 'node:fs';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Color } from '@molstar/core/util/color';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { PostprocessingParams, type PostprocessingProps } from '@molstar/graphics/canvas3d/passes/postprocessing';
import { IlluminationParams, type IlluminationProps } from '@molstar/graphics/canvas3d/passes/illumination';
import { ImageParams, type ImageProps } from '@molstar/graphics/canvas3d/passes/image';
import { ClipGhostParams } from '@molstar/graphics/canvas3d/passes/clip-ghost';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

// A tiled image equals the frame rendered whole: each effect on 1CBS rendered at `Size`² in one target, and again with
// targets of `TileTarget` a side (`ImagePass.getPixels`: tiles with an overlap, stitched). The cases marked `known`
// differ today (a pattern or size keyed to the tile, a reach past the overlap): `it.fails`, so that a fix flips them.
// SMAA is not here: its lookup textures are decoded images, Node has no decoder (the visual tests cover it).

const Size = 240;
/** a target side that splits `Size` into tiles (a few a side, with its overlap) */
const TileTarget = 128;
/** `MOLSTAR_TILES_MEASURE=1`: every case a plain test, its difference printed (the `known` list measured again) */
const Measure = !!process.env.MOLSTAR_TILES_MEASURE;

/**
 * How two RGBA images of one width differ: the largest channel difference (`max`), the pixels off by more than one
 * level (`pixels`), and the most of those on one row or column (`line`): a seam runs along a tile edge, scattered
 * pixels are a silhouette's coverage flipping under the tile's projection (its float rounding); `differ`, the pixels
 * off at all (a pattern keyed to the tile, a dither, shows there: within a level)
 */
/** `pixels` and `line` count the pixels off by more than `levels` */
function compare(a: Uint8Array, b: Uint8Array, width: number, levels = 1) {
  const height = a.length / 4 / width;
  const rows = new Uint32Array(height);
  const cols = new Uint32Array(width);
  let max = 0;
  let pixels = 0;
  let differ = 0;
  for (let y = 0; y < height; ++y) {
    for (let x = 0; x < width; ++x) {
      let d = 0;
      for (let c = 0; c < 4; ++c) d = Math.max(d, Math.abs(a[(y * width + x) * 4 + c] - b[(y * width + x) * 4 + c]));
      max = Math.max(max, d);
      if (d > 0) ++differ;
      if (d > levels) {
        ++pixels;
        ++rows[y];
        ++cols[x];
      }
    }
  }
  return { max, pixels, line: Math.max(0, ...rows, ...cols), differ };
}

/** Everything off: a case turns on what it is about */
const Plain: Partial<PostprocessingProps> = {
  enabled: true,
  occlusion: { name: 'off', params: {} },
  shadow: { name: 'off', params: {} },
  outline: { name: 'off', params: {} },
  dof: { name: 'off', params: {} },
  antialiasing: { name: 'off', params: {} },
  sharpening: { name: 'off', params: {} },
  bloom: { name: 'off', params: {} },
  background: { variant: { name: 'off', params: {} } },
};

function on<K extends 'occlusion' | 'shadow' | 'outline' | 'dof' | 'sharpening' | 'bloom'>(
  key: K,
  params: object = {},
): Partial<PostprocessingProps> {
  const def = PostprocessingParams[key] as PD.Mapped<any>;
  return { [key]: { name: 'on', params: { ...PD.getDefaultValues(def.map('on').params), ...params } } };
}

/** the multi-scale levels on, their defaults and `params` */
function multiScaleOn(params: object = {}) {
  const ssao = (PostprocessingParams.occlusion as PD.Mapped<any>).map('on').params;
  return { name: 'on', params: { ...PD.getDefaultValues(ssao.multiScale.map('on').params), ...params } };
}

/** a plane through `center`, tilted to the view: what it removes nearer than what is left */
function clipThrough(center: Vec3) {
  const plane = {
    type: 'plane',
    invert: false,
    position: Vec3.clone(center),
    rotation: { axis: Vec3.create(0, 1, 0), angle: 60 },
    scale: Vec3.create(1, 1, 1),
    transform: Mat4.identity(),
  };
  return { variant: 'pixel', objects: [plane] };
}

interface Case {
  readonly name: string;
  readonly postprocessing?: Partial<PostprocessingProps>;
  readonly pixelRatio?: number;
  readonly orthographic?: boolean;
  /**
   * a representation added for the case (removed after it): `type` and its params, or a function of the structure's
   * center giving them
   */
  readonly repr?: { readonly type: string; readonly typeParams: object | ((center: Vec3) => object) };
  /** the image's direct volumes' resolution (default 0.5, the pass's) and its clip ghost (default off) */
  readonly image?: Partial<Pick<ImageProps, 'volumeResolutionScale' | 'clipGhost'>>;
  /** differs today, with why */
  readonly known?: string;
  /** off at all in at most 0.1% of the pixels: a pattern within a level (a dither) keyed to the frame, not the tile */
  readonly exact?: boolean;
  /** the overlap asked for (`ImagePixelsOptions.overlap`): the budget an effect past it reads the context by */
  readonly overlap?: number;
  /** the frame and the target side, where the case's overlap needs larger tiles (default `Size`, `TileTarget`) */
  readonly size?: readonly [frame: number, target: number];
  /** the levels a pixel may be off by (default 1), with why */
  readonly levels?: readonly [levels: number, why: string];
  /** the share of the pixels that may be off (default 0.1%), with why */
  readonly pixels?: readonly [share: number, why: string];
  /** the most pixels off on a row or column (default 4), with why */
  readonly line?: readonly [pixels: number, why: string];
  /** the background's colour (default white) */
  readonly background?: number;
  /** the guard band on (`ImageParams.guardBand`, `auto`): the tiles on the frame's edges render past it */
  readonly guardBand?: boolean;
  /** illumination on (at full quality in an image, whatever the frame times), with these props */
  readonly illumination?: Partial<IlluminationProps>;
}

/**
 * Illumination with long rays: past the tile the context's coarser cells tell where one is looked at, elsewhere than in
 * the whole frame: its noise is another, that of 512 rays a level or two. The pixels off by more than 2 are 0.1%, 0.3%
 * with the lights' shadows, 4 and 13 on a line; with none of the context's cells, or its looks not in the context, 1.9%
 * and more, 34 and more
 */
const LongRays: Pick<Case, 'levels' | 'pixels' | 'line'> = {
  levels: [2, "the light's noise"],
  pixels: [0.005, "the light's noise"],
  line: [20, "the light's noise, scattered"],
};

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
    // the noise the frame's pixels', the quality the iteration's (32 iterations, the default); its denoise within the
    // overlap, its paths (their reach bounded at the near plane) past the tile reading the frame's context's tracing
    // input: short rays, most within the tile (the lights' rays in a case of their own)
    name: 'illumination',
    illumination: { maxIterations: 5, rayDistance: 4, shadowEnable: false },
    line: [6, "a ray's hit tested against the context's coarser input: a pixel's sample off, scattered"],
  },
  {
    // long rays (the default distance): many past the tile
    name: 'illumination, past the tile',
    illumination: { maxIterations: 5, rayDistance: 256, shadowEnable: false },
    ...LongRays,
  },
  {
    // the lights' rays as well
    name: 'illumination, shadows of the lights',
    illumination: { maxIterations: 5, rayDistance: 256, shadowEnable: true },
    ...LongRays,
  },
  {
    // bloom's coarser levels gathered by a first pass over the tiles, which traces one iteration (bloom reads the
    // tracing input's shading, not the traced light)
    name: 'illumination, bloom at its largest reach',
    postprocessing: on('bloom', { mode: 'luminosity', threshold: 0, reach: 0.25 }),
    illumination: { maxIterations: 3, rayDistance: 4 },
    line: [6, "a ray's hit tested against the context's coarser input: a pixel's sample off, scattered"],
    pixels: [
      0.0015,
      "the context's texels centered on every other frame pixel (as the depth levels' cells): a read 0 or 1 pixel off",
    ],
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
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    await plugin.init();
    const cif = readFileSync(new URL('../../../../../data/examples/1cbs_updated.cif', import.meta.url), 'utf8');
    const data = await plugin.builders.data.rawData({ data: cif, label: '1cbs' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
    await plugin.builders.structure.hierarchy.applyPreset(trajectory, 'default');
    // the cartoon at the built trace's segments (8/16): at its finest grid the triangles are smaller than a pixel here,
    // and one more pixel of a silhouette flips under a tile's projection, which coarse occlusion spreads
    for (const cell of [...plugin.state.data.cells.values()]) {
      if ((cell.params as any)?.values?.type?.name !== 'cartoon') continue;
      const params = { quality: 'custom', tubeLevel: 1 };
      await plugin
        .build()
        .to(cell.transform.ref)
        .update((old: any) => ({ ...old, type: { ...old.type, params: { ...old.type.params, ...params } } }))
        .commit();
    }
    plugin.canvas3d!.commit(true);
  }, 120_000);

  afterAll(() => {
    plugin?.canvas3d?.graphics.setPixelScale(1);
    plugin?.dispose();
  });

  async function render(c: Case) {
    if (!c.repr) return renderCase(c);
    const structure = plugin.managers.structure.hierarchy.current.structures[0].cell;
    const { typeParams } = c.repr;
    const center = structure.obj!.data.boundary.sphere.center;
    const repr = await plugin.builders.structure.representation.addRepresentation(structure, {
      type: c.repr.type as any,
      typeParams: (typeof typeParams === 'function' ? typeParams(center) : typeParams) as any,
    });
    try {
      return await renderCase(c);
    } finally {
      await plugin.build().delete(repr.ref).commit();
    }
  }

  async function renderCase(c: Case) {
    const canvas = plugin.canvas3d!;
    const pass = plugin.renderer.imagePass;
    canvas.graphics.setPixelScale(c.pixelRatio ?? 1);
    canvas.camera.setState({ mode: c.orthographic ? 'orthographic' : 'perspective' });
    canvas.setProps({ renderer: { ...canvas.props.renderer, backgroundColor: Color(c.background ?? 0xffffff) } });
    canvas.commit(true);
    pass.setProps({
      multiSample: { ...pass.props.multiSample, mode: 'off' },
      postprocessing: PD.merge(PostprocessingParams, pass.props.postprocessing, { ...Plain, ...c.postprocessing }),
      illumination: { ...PD.getDefaultValues(IlluminationParams), enabled: !!c.illumination, ...c.illumination },
      guardBand: { name: c.guardBand ? 'auto' : 'off', params: {} },
      volumeResolutionScale: c.image?.volumeResolutionScale ?? ImageParams.volumeResolutionScale.defaultValue,
      clipGhost: c.image?.clipGhost ?? { name: 'off', params: {} },
    });
    await pass.updateBackground();
    const [size, target] = c.size ?? [Size, TileTarget];
    const whole = await pass.getPixels(SyncRuntimeContext, size, size);
    const tiled = await pass.getPixels(SyncRuntimeContext, size, size, { maxTargetSize: target, overlap: c.overlap });
    return { whole, tiled, d: compare(whole.data, tiled.data, size, c.levels?.[0]) };
  }

  for (const c of Cases) {
    // at most 1 level for 99.9% of the pixels; no seam (a line of them along a tile edge)
    (c.known && !Measure ? it.fails : it)(c.known ? `${c.name} (known: ${c.known})` : c.name, async () => {
      const { whole, tiled, d } = await render(c);
      const size = c.size?.[0] ?? Size;
      if (Measure)
        process.stderr.write(`tiles ${c.name}: ${JSON.stringify({ ...d, tiles: tiled.grid.tiles.length, overlap: tiled.grid.overlap, band: [whole.grid.band, tiled.grid.band, tiled.grid.align] })}
`);
      expect(tiled.grid.tiles.length).toBeGreaterThan(1);
      expect(whole.grid.tiles.length).toBe(1);
      expect(new Set(whole.data).size).toBeGreaterThan(4);
      expect(d.pixels, JSON.stringify(d)).toBeLessThanOrEqual(size * size * (c.pixels?.[0] ?? 0.001));
      expect(d.line, JSON.stringify(d)).toBeLessThanOrEqual(c.line?.[0] ?? 4);
      if (c.exact) expect(d.differ, JSON.stringify(d)).toBeLessThanOrEqual(size * size * 0.001);
    });
  }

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
