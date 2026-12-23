/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Canvas3D } from '@molstar/graphics/canvas3d/canvas3d';
import type { WebGPUContext } from '@molstar/graphics/gl/webgpu/context';
import { now } from '@molstar/core/util/now';

// What the levels of detail change from frame to frame along a camera path, the popping: frame `i` drawn with the
// levels of frame `i - 1` (`RendererProps.freezeLevels`: the camera moved, the levels not) and with its own, the two
// images compared. The same view in both, so neither the motion nor aliasing is in the difference.

/** A frame's change: the mean luma difference in % of full scale, the share of pixels changed by more than 8/255 in % */
export interface LumaChange {
  readonly mean: number;
  readonly share: number;
}

/** The change a frame along a path, its floor and its control, each a value a frame from the second */
export interface LevelChange {
  /** the levels' change: frame `i` with the levels of frame `i - 1` against with its own */
  readonly levels: readonly LumaChange[];
  /** a frame drawn twice alike: what differs without a change (readbacks arriving, an occlusion test a frame late) */
  readonly floors: readonly LumaChange[];
  /** a frame frozen at its own view against it not frozen: what freezing changes by itself (nothing, if every level is
   * by the frozen view) */
  readonly controls: readonly LumaChange[];
  /** the objects whose spheres the sphere raster drew while it measured (`sphereRasterResolves`): 0 none */
  readonly rasterResolves: number;
  /**
   * the levels' change a frame weighed by what the camera's step changes in the same place (`getMaskedChange`): a
   * change where the picture moves anyway counts less, in % of full scale as `mean`
   */
  readonly masked: readonly number[];
  /**
   * the levels' change a frame above its tiles' change at the frames either side (`getAbruptChange`): a change that
   * comes and goes at once counts, a steady one not, in % of full scale as `mean`
   */
  readonly abrupt: readonly number[];
}

/** The tiles' side in pixels of the tile metrics (`getTileChange`) */
const TileSize = 8;

/** The summed absolute luma difference of `a` and `b` per tile of `TileSize` pixels, the image `width` wide */
export function getTileChange(a: Float32Array, b: Float32Array, width: number) {
  const height = Math.floor(a.length / width);
  const tx = Math.ceil(width / TileSize);
  const out = new Float32Array(tx * Math.ceil(height / TileSize));
  for (let y = 0; y < height; ++y) {
    for (let x = 0; x < width; ++x) {
      const i = y * width + x;
      out[Math.floor(y / TileSize) * tx + Math.floor(x / TileSize)] += Math.abs(a[i] - b[i]);
    }
  }
  return out;
}

/**
 * The levels' change `level` (per tile, `getTileChange`) weighed by the camera step's own change `motion` in the
 * same tiles: `Σ L² / (L + M)` over the pixels' count (`pixels`), in %; the level's change where nothing else moves,
 * half of it where the motion's is as large
 */
export function getMaskedChange(level: Float32Array, motion: Float32Array, pixels: number) {
  let sum = 0;
  for (let t = 0; t < level.length; ++t) {
    const l = level[t];
    if (l > 0) sum += (l * l) / (l + motion[t]);
  }
  return (sum / Math.max(1, pixels)) * 100;
}

/**
 * Per frame of `tiles` (each frame's levels' change per tile), the change above the larger of its tiles' change at the
 * frames before and after (0 past the path's ends), over the pixels' count, in %
 */
export function getAbruptChange(tiles: readonly Float32Array[], pixels: number) {
  return tiles.map((cur, i) => {
    let sum = 0;
    for (let t = 0; t < cur.length; ++t) {
      const around = Math.max(tiles[i - 1]?.[t] ?? 0, tiles[i + 1]?.[t] ?? 0);
      sum += Math.max(0, cur[t] - around);
    }
    return (sum / Math.max(1, pixels)) * 100;
  });
}

/** The luma of each pixel of an RGBA image, 0 to 1 */
export function getLuma(rgba: ArrayLike<number>, out = new Float32Array(rgba.length / 4)) {
  for (let i = 0, il = out.length; i < il; ++i) {
    out[i] = (0.2126 * rgba[i * 4] + 0.7152 * rgba[i * 4 + 1] + 0.0722 * rgba[i * 4 + 2]) / 255;
  }
  return out;
}

/** The change between two images' luma (`getLuma`) */
export function getLumaChange(a: Float32Array, b: Float32Array): LumaChange {
  let sum = 0;
  let changed = 0;
  for (let i = 0, il = a.length; i < il; ++i) {
    const d = Math.abs(a[i] - b[i]);
    sum += d;
    if (d > 8 / 255) changed += 1;
  }
  const n = Math.max(1, a.length);
  return { mean: (sum / n) * 100, share: (changed / n) * 100 };
}

/**
 * Draws `canvas` until what its view asked for is made and returns the image's luma: `frames` frames, each with the
 * cull's read-backs landed and the work they asked for done
 */
export async function drawSettled(canvas: Canvas3D, frames = 6) {
  const graphics = canvas.graphics as WebGPUContext;
  let time = now();
  for (let i = 0; i < frames; ++i) {
    canvas.commit(true);
    canvas.requestDraw();
    canvas.tick((time += 100) as now.Timestamp, { isSynchronous: true });
    await graphics.waitForGpuCommandsComplete();
    // a turn of the event loop for Dawn's callbacks (the read-backs): `setImmediate`, not a timeout, which waits for
    // the system timer's tick on Windows (about 15 ms; most of a frame here)
    await new Promise((r) => setImmediate(r));
    await graphics.resources.pending.whenReady();
  }
  return getLuma((await graphics.readDrawingBuffer()).data);
}

/**
 * The levels' change along a path of `frames` views (`setView(i)` sets the camera of view `i`): for each view from the
 * second, the image with the levels of the view before against with its own, beside its floor and control. The sphere
 * raster as it is set: its split by the frozen plane too, within the near plane by the camera's own
 */
export async function getLevelChange(
  canvas: Canvas3D,
  setView: (i: number) => void,
  frames: number,
): Promise<LevelChange> {
  const freeze = (freezeLevels: boolean) => canvas.setProps({ renderer: { ...canvas.props.renderer, freezeLevels } });
  const levels: LumaChange[] = [];
  const floors: LumaChange[] = [];
  const controls: LumaChange[] = [];
  const stats = (canvas.graphics as WebGPUContext).stats;
  const resolves = stats.sphereRasterResolves;
  const masked: number[] = [];
  const tiles: Float32Array[] = [];
  // the image's width (the tiles' rows) and its pixels' count
  let width = 0;
  let pixels = 1;
  try {
    setView(0);
    let own = await drawSettled(canvas);
    for (let i = 1; i < frames; ++i) {
      // the levels of view `i - 1` (drawn last, not frozen): first at its own view, where freezing changes nothing (the
      // control), then at view `i`
      freeze(true);
      controls.push(getLumaChange(await drawSettled(canvas), own));
      setView(i);
      const before = await drawSettled(canvas);
      freeze(false);
      const last = own;
      own = await drawSettled(canvas);
      floors.push(getLumaChange(await drawSettled(canvas), own));
      levels.push(getLumaChange(before, own));
      // the tile metrics: the levels' change against the camera step's (the view before with its levels, and this
      // view with the same levels)
      width ||= (await (canvas.graphics as WebGPUContext).readDrawingBuffer()).width;
      const level = getTileChange(before, own, width);
      pixels = own.length;
      masked.push(getMaskedChange(level, getTileChange(before, last, width), pixels));
      tiles.push(level);
    }
  } finally {
    freeze(false);
  }
  return {
    levels,
    floors,
    controls,
    rasterResolves: stats.sphereRasterResolves - resolves,
    masked,
    abrupt: getAbruptChange(tiles, pixels),
  };
}
