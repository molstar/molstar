/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { expect, it } from 'vitest';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Color } from '@molstar/core/util/color';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { PostprocessingParams, type PostprocessingProps } from '@molstar/graphics/canvas3d/passes/postprocessing';
import { IlluminationParams, type IlluminationProps } from '@molstar/graphics/canvas3d/passes/illumination';
import { ImageParams, type ImageProps } from '@molstar/graphics/canvas3d/passes/image';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';

// A tiled image equals the frame rendered whole: each effect on 1CBS rendered at `Size`² in one target, and again with
// targets of `TileTarget` a side (`ImagePass.getPixels`: tiles with an overlap, stitched). The cases marked `known`
// differ today (a pattern or size keyed to the tile, a reach past the overlap): `it.fails`, so that a fix flips them.
// SMAA is not here: its lookup textures are decoded images, Node has no decoder (the visual tests cover it).

export const Size = 240;
/** a target side that splits `Size` into tiles (a few a side, with its overlap) */
export const TileTarget = 128;
/** `MOLSTAR_TILES_MEASURE=1`: every case a plain test, its difference printed (the `known` list measured again) */
export const Measure = !!process.env.MOLSTAR_TILES_MEASURE;

/**
 * How two RGBA images of one width differ: the largest channel difference (`max`), the pixels off by more than one
 * level (`pixels`), and the most of those on one row or column (`line`): a seam runs along a tile edge, scattered
 * pixels are a silhouette's coverage flipping under the tile's projection (its float rounding); `differ`, the pixels
 * off at all (a pattern keyed to the tile, a dither, shows there: within a level)
 */
/** `pixels` and `line` count the pixels off by more than `levels` */
export function compare(a: Uint8Array, b: Uint8Array, width: number, levels = 1) {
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
export const Plain: Partial<PostprocessingProps> = {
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

export function on<K extends 'occlusion' | 'shadow' | 'outline' | 'dof' | 'sharpening' | 'bloom'>(
  key: K,
  params: object = {},
): Partial<PostprocessingProps> {
  const def = PostprocessingParams[key] as PD.Mapped<any>;
  return { [key]: { name: 'on', params: { ...PD.getDefaultValues(def.map('on').params), ...params } } };
}

/** the multi-scale levels on, their defaults and `params` */
export function multiScaleOn(params: object = {}) {
  const ssao = (PostprocessingParams.occlusion as PD.Mapped<any>).map('on').params;
  return { name: 'on', params: { ...PD.getDefaultValues(ssao.multiScale.map('on').params), ...params } };
}

/** a plane through `center`, tilted to the view: what it removes nearer than what is left */
export function clipThrough(center: Vec3) {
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

export interface Case {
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

/** 1CBS as the default preset draws it, a canvas of `Size`² */
export async function createTiledPlugin(): Promise<HeadlessPluginContext> {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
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
  return plugin;
}

async function render(plugin: HeadlessPluginContext, c: Case) {
  if (!c.repr) return renderCase(plugin, c);
  const structure = plugin.managers.structure.hierarchy.current.structures[0].cell;
  const { typeParams } = c.repr;
  const center = structure.obj!.data.boundary.sphere.center;
  const repr = await plugin.builders.structure.representation.addRepresentation(structure, {
    type: c.repr.type as any,
    typeParams: (typeof typeParams === 'function' ? typeParams(center) : typeParams) as any,
  });
  try {
    return await renderCase(plugin, c);
  } finally {
    await plugin.build().delete(repr.ref).commit();
  }
}

async function renderCase(plugin: HeadlessPluginContext, c: Case) {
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

/** A test for each of `cases`: its image in tiles against the whole */
export function testCases(getPlugin: () => HeadlessPluginContext, cases: readonly Case[]) {
  for (const c of cases) {
    // at most 1 level for 99.9% of the pixels; no seam (a line of them along a tile edge)
    (c.known && !Measure ? it.fails : it)(c.known ? `${c.name} (known: ${c.known})` : c.name, async () => {
      const { whole, tiled, d } = await render(getPlugin(), c);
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
}
