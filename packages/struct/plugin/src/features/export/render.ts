/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The one image path (plugin › Canvas › Image, steps 2–5), loaded with the first image: render offscreen with the
// engine's image pass at the frame's size (tiled past the render target's limit), the overlays drawn into the pixels,
// crop, encode. The canvas, its props, the scene and the camera are untouched: the image pass is the export's own.

import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { computeGainMap, writeGainMapJpeg } from '@molstar/io/writer/gain-map-jpeg';
import type { Canvas3D } from '@molstar/graphics/canvas3d/canvas3d';
import { ImagePass, type ImageProps } from '@molstar/graphics/canvas3d/passes/image';
import type { ImageRect } from '@molstar/graphics/canvas3d/passes/image-tiles';
import { codedError } from '../../reporting/errors.js';
import type { CanvasConfig } from '../canvas/config.js';
import type { CanvasLook } from '../canvas/look.js';
import {
  cropExpand,
  DefaultHdrHeadroom,
  DefaultImageQuality,
  drawnCrop,
  type ExportPlan,
  type ImageRequest,
  type ImageResult,
  isAutoCrop,
} from './plan.js';
import { inkedHelper } from '../canvas/helper-ink.js';
import { gridOf, guardBandOf, noEncoder, type PlanEnv } from './plan.js';
import { drawLegends, type ImageLegend } from './legend-overlay.js';

/** The image pass of each canvas, made once and kept (its targets are released after each render). */
const Passes = new WeakMap<Canvas3D, ImagePass>();

export interface RenderEnv extends PlanEnv {
  readonly canvas3d: Canvas3D;
  readonly config: CanvasConfig;
  readonly look: CanvasLook;
  /** Before each tile (`done` of `of`). */
  onTile?(done: number, of: number): void;
  /** An effect turned off for a tiled render: one warning. */
  warn?(off: readonly string[]): void;
  /** A JPEG HDR saved as a plain JPEG: why (no half-float images, nothing brighter than white). */
  noHdr?(reason: string): void;
  /** The legends of the themes in use (the canvas corner's): drawn in when the request asks for its Legend. */
  readonly legends?: readonly ImageLegend[];
}

/** The image pass's props: the canvas's (the image as the canvas draws it), the look's background, the request's. */
function passProps(c: Canvas3D, req: FrameRequest, env: RenderEnv, off: readonly string[]): Partial<ImageProps> {
  const p = c.props;
  // on the image's own edge, whatever lies over the canvas's: its props never say how far up it is drawn
  const helper = inkedHelper(p.camera.helper, p.renderer.backgroundColor);
  const postprocessing = { ...p.postprocessing };
  // what reaches past a tile's overlap and reads no context (`gridOf`'s `off`), by its post-processing id
  for (const id of off)
    if (id !== 'enabled' && id in postprocessing) (postprocessing as any)[id] = { name: 'off', params: {} };
  // the person's choice (v5's: the canvas's rays, doubled by each extra iteration, one ray an iteration) else the
  // config's count of the canvas's iterations; an image traces at full quality, never adapted to the frame time (the
  // engine's image pass)
  const extra = req.illumination?.extraIterations;
  const { maxIterations, rendersPerFrame } = p.illumination;
  const tracing: Partial<ImageProps['illumination']> =
    extra !== undefined
      ? {
          maxIterations: Math.ceil(Math.log2(2 ** (maxIterations + extra) * rendersPerFrame[1])),
          rendersPerFrame: [1, 1],
        }
      : { maxIterations: Math.ceil(Math.log2(Math.max(1, env.config.illumination.exportIterations))) };
  return {
    transparentBackground: req.transparent ?? env.look.background.transparent,
    cameraHelper: {
      ...helper,
      axes: req.overlays?.axes ? helper.axes : { name: 'off', params: {} },
      scale: req.overlays?.scale ? helper.scale : { name: 'off', params: {} },
    } as ImageProps['cameraHelper'],
    // a draft (a sample read for what it draws, not its light): no multi-sampling, no path tracing
    multiSample: { ...p.multiSample, mode: req.draft ? 'off' : 'on', reuseOcclusion: false },
    postprocessing,
    marking: { ...p.marking },
    clipGhost: p.clipGhost,
    dpoitIterations: p.dpoitIterations,
    volumeResolutionScale: p.volumeResolutionScale,
    guardBand: { name: guardBandOf(req, env), params: {} },
    illumination: {
      ...p.illumination,
      ...tracing,
      enabled: p.illumination.enabled && !req.draft,
    },
    // the look's background asked for; the engine's image pass draws with the canvas's own renderer, so the picture's
    // background is the canvas's (`drawnBackground`), what Auto-crop compares against
    renderer: {
      ...p.renderer,
      backgroundColor: env.look.background.color as ImageProps['renderer']['backgroundColor'],
    },
  };
}

/**
 * The background the picture is drawn on: the canvas's renderer's (v5's `canvasProps.renderer.backgroundColor`), the
 * shown one over the look's (a light theme's white). Auto-crop and Crop compare against it, never the look's color.
 */
export function drawnBackground(c: Pick<Canvas3D, 'props'>): number {
  return c.props.renderer.backgroundColor as number;
}

/** The box of what is drawn: pixels not transparent, or not the background's color; the whole frame when empty. */
export function contentBox(px: Uint8Array, w: number, h: number, background: number, transparent: boolean): ImageRect {
  const br = (background >> 16) & 255;
  const bg = (background >> 8) & 255;
  const bb = background & 255;
  let x0 = w;
  let y0 = h;
  let x1 = -1;
  let y1 = -1;
  for (let y = 0; y < h; ++y)
    for (let x = 0; x < w; ++x) {
      const o = (y * w + x) * 4;
      const drawn = transparent
        ? px[o + 3] > 0
        : Math.abs(px[o] - br) > 1 || Math.abs(px[o + 1] - bg) > 1 || Math.abs(px[o + 2] - bb) > 1;
      if (!drawn) continue;
      if (x < x0) x0 = x;
      if (x > x1) x1 = x;
      if (y < y0) y0 = y;
      if (y > y1) y1 = y;
    }
  if (x1 < 0) return { x: 0, y: 0, width: w, height: h };
  return { x: x0, y: y0, width: x1 - x0 + 1, height: y1 - y0 + 1 };
}

/**
 * The box of what `c` drew in `px` (`w` × `h` RGBA): against the background as the picture has it (tone mapping maps
 * it), the canvas's where its corners differ; transparent: the pixels not transparent.
 */
export function drawnBox(
  px: Uint8Array,
  w: number,
  h: number,
  c: Pick<Canvas3D, 'props'>,
  transparent: boolean,
): ImageRect {
  return contentBox(px, w, h, ImagePass.backgroundIn(px, w, h, drawnBackground(c)), transparent);
}

/**
 * `r` grown by `margin` of its size on each side, kept inside the frame `w` × `h` (Auto-crop's margin,
 * `config.export.crop.autoMargin`): what is drawn never touches the picture's edge.
 */
export function withMargin(r: ImageRect, w: number, h: number, margin: number): ImageRect {
  if (!(margin > 0)) return r;
  const x0 = Math.max(0, Math.floor(r.x - r.width * margin));
  const y0 = Math.max(0, Math.floor(r.y - r.height * margin));
  const x1 = Math.min(w, Math.ceil(r.x + r.width + r.width * margin));
  const y1 = Math.min(h, Math.ceil(r.y + r.height + r.height * margin));
  return { x: x0, y: y0, width: x1 - x0, height: y1 - y0 };
}

/** `r` grown by `px` frame pixels on each side (a crop's Expand), kept inside the frame `w` × `h`. */
export function expandRegion(r: ImageRect, w: number, h: number, px: number): ImageRect {
  if (!(px > 0)) return r;
  const x0 = Math.max(0, r.x - px);
  const y0 = Math.max(0, r.y - px);
  const x1 = Math.min(w, r.x + r.width + px);
  const y1 = Math.min(h, r.y + r.height + px);
  return { x: x0, y: y0, width: x1 - x0, height: y1 - y0 };
}

/** A request's drawn crop in the frame's pixels with its Expand; none without one (no crop, Auto-crop). */
export function drawnRegion(crop: ImageRequest['crop'], w: number, h: number): ImageRect | undefined {
  const box = drawnCrop(crop);
  return box ? expandRegion(cropRegion(box, w, h), w, h, cropExpand(crop)) : undefined;
}

function cropPixels<T extends Uint8Array | Float32Array>(px: T, w: number, r: ImageRect): T {
  const out = new (px.constructor as new (n: number) => T)(r.width * r.height * 4);
  for (let j = 0; j < r.height; ++j) {
    const src = ((r.y + j) * w + r.x) * 4;
    out.set(px.subarray(src, src + r.width * 4), j * r.width * 4);
  }
  return out;
}

/** A crop box (fractions) in the frame's pixels: its edges rounded, clamped to the frame (never past it). */
export function cropRegion(
  box: { x: number; y: number; width: number; height: number },
  w: number,
  h: number,
): ImageRect {
  const x0 = Math.max(0, Math.min(w - 1, Math.round(box.x * w)));
  const y0 = Math.max(0, Math.min(h - 1, Math.round(box.y * h)));
  const x1 = Math.max(x0 + 1, Math.min(w, Math.round((box.x + box.width) * w)));
  const y1 = Math.max(y0 + 1, Math.min(h, Math.round((box.y + box.height) * h)));
  return { x: x0, y: y0, width: x1 - x0, height: y1 - y0 };
}

/** At least `minPx` a side, grown about its center inside the frame. */
function atLeast(r: ImageRect, w: number, h: number, minPx: number): ImageRect {
  const grow = (start: number, size: number, max: number) => {
    if (size >= minPx) return [start, size] as const;
    const s = Math.min(Math.max(0, Math.round(start - (minPx - size) / 2)), max - minPx);
    return [s, minPx] as const;
  };
  const [x, width] = grow(r.x, r.width, w);
  const [y, height] = grow(r.y, r.height, h);
  return { x, y, width, height };
}

/**
 * Auto-crop's region of a `w` × `h` frame from the box of what is drawn (its pixels): Auto-crop's margin
 * (`config.export.crop.autoMargin`), then the request's Expand, at least `config.export.crop.minPx` a side, inside the
 * frame. An image's, and a video's from the box every frame fits.
 */
export function autoRegion(
  box: ImageRect,
  w: number,
  h: number,
  crop: ImageRequest['crop'],
  config: Pick<CanvasConfig['export']['crop'], 'autoMargin' | 'minPx'>,
): ImageRect {
  return atLeast(expandRegion(withMargin(box, w, h, config.autoMargin), w, h, cropExpand(crop)), w, h, config.minPx);
}

/** A sphere and a camera, as the engine has them (`fov` in radians, vertical). */
export interface TurnView {
  readonly sphere: { readonly center: ArrayLike<number>; readonly radius: number };
  readonly camera: {
    readonly position: ArrayLike<number>;
    readonly target: ArrayLike<number>;
    readonly fov: number;
    readonly mode: 'perspective' | 'orthographic';
  };
}

const dist = (a: ArrayLike<number>, b: ArrayLike<number>) => Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);

/**
 * The box of a `w` × `h` frame a turn of the camera about its target keeps the drawing in (a video's Spin and Rock):
 * the scene's sphere grown to be centred at the target (its radius plus its centre's distance), which a turn about the
 * target leaves in place, projected at the camera (the target is the frame's middle). The whole frame where the camera
 * is inside it or the scene is empty.
 */
export function turnBox({ sphere, camera }: TurnView, w: number, h: number): ImageRect {
  const whole = { x: 0, y: 0, width: w, height: h };
  const d = dist(camera.position, camera.target);
  const r = sphere.radius + dist(sphere.center, camera.target);
  const t = Math.tan(camera.fov / 2);
  if (!(sphere.radius > 0 && d > 0 && t > 0) || (camera.mode === 'perspective' && r >= d)) return whole;
  // the outline's half-height in the frame's height: its tangent cone (perspective), its radius (orthographic)
  const k = camera.mode === 'perspective' ? r / Math.sqrt(d * d - r * r) / t : r / (d * t);
  const px = (k * h) / 2;
  const x0 = Math.max(0, Math.floor(w / 2 - px));
  const y0 = Math.max(0, Math.floor(h / 2 - px));
  const x1 = Math.min(w, Math.ceil(w / 2 + px));
  const y1 = Math.min(h, Math.ceil(h / 2 + px));
  return x1 > x0 && y1 > y0 ? { x: x0, y: y0, width: x1 - x0, height: y1 - y0 } : whole;
}

/** The browser's encoding of `px` (`w` × `h`) as `type`: JPEG and WebP. */
function browserEncode(px: Uint8Array, w: number, h: number, type: string, quality: number, format: string) {
  const Offscreen = (globalThis as { OffscreenCanvas?: typeof OffscreenCanvas }).OffscreenCanvas;
  if (!Offscreen)
    throw codedError('struct.export.format-unsupported', noEncoder(format as ImageRequest['format']) ?? '');
  const canvas = new Offscreen(w, h);
  const c2d = canvas.getContext('2d')!;
  c2d.putImageData(new ImageData(new Uint8ClampedArray(px), w, h), 0, 0);
  return canvas.convertToBlob({ type, quality });
}

/**
 * `px` as `req`'s format; JPEG HDR with `hdr` (the same pixels in the extended range: `ImagePass.getHdrImagePixels`):
 * the standard JPEG with its gain map, a plain JPEG where there is none (`noHdr` says why)
 */
async function encode(
  px: Uint8Array,
  w: number,
  h: number,
  req: ImageRequest,
  hdr?: Float32Array,
  noHdr?: (reason: string) => void,
): Promise<ImageResult> {
  const format = req.format ?? 'png';
  if (format === 'rgba') return px;
  if (format === 'png') return (await import('./png.js')).encodePng(px, w, h);
  const quality = req.quality ?? DefaultImageQuality;
  if (format !== 'jpeg-hdr') return browserEncode(px, w, h, `image/${format}`, quality, format);
  const base = await browserEncode(px, w, h, 'image/jpeg', quality, format);
  if (!hdr) {
    noHdr?.('this device has no half-float images');
    return base;
  }
  const gainMap = computeGainMap(px, hdr, w, h, { maxBoost: req.headroom ?? DefaultHdrHeadroom });
  if (!gainMap) {
    noHdr?.('nothing in the image is brighter than white');
    return base;
  }
  const map = await browserEncode(gainMap.data, gainMap.width, gainMap.height, 'image/jpeg', quality, format);
  const bytes = writeGainMapJpeg(
    new Uint8Array(await base.arrayBuffer()),
    new Uint8Array(await map.arrayBuffer()),
    gainMap.metadata,
  );
  return new Blob([bytes as Uint8Array<ArrayBuffer>], { type: 'image/jpeg' });
}

/** Where a drawn overlay changed the standard pixels (`before` to `after`): the HDR pixels its, so it gains nothing. */
function overlayInto(hdr: Float32Array, before: Uint8Array, after: Uint8Array) {
  for (let i = 0; i < after.length; i += 4) {
    if (before[i] === after[i] && before[i + 1] === after[i + 1] && before[i + 2] === after[i + 2]) continue;
    hdr[i] = after[i] / 255;
    hdr[i + 1] = after[i + 1] / 255;
    hdr[i + 2] = after[i + 2] / 255;
    hdr[i + 3] = after[i + 3] / 255;
  }
}

/** The pass made ready for `plan` (props once: what reaches past a tile's overlap turned off with one warning). */
function prepare(req: FrameRequest, plan: ExportPlan, env: RenderEnv) {
  const c = env.canvas3d;
  const grid = gridOf(
    plan.width,
    plan.height,
    { ...env, maxTarget: ImagePass.maxTargetSize(c.graphics) },
    guardBandOf(req, env),
  );
  let pass = Passes.get(c);
  if (!pass) Passes.set(c, (pass = c.getImagePass({})));
  // what reaches past a tile's overlap at this zoom and reads no context (`gridOf`): turned off for the render
  const off = grid.tiles > 1 ? grid.off : [];
  const props = passProps(c, req, env, off);
  pass.setProps(props);
  if (off.length) env.warn?.(off);
  return { pass, grid, off, props };
}

/** Renders `plan` of `req`; aborted between tiles by the request's or the run's signal. */
export async function renderImage(req: ImageRequest, plan: ExportPlan, env: RenderEnv, signal: AbortSignal) {
  const c = env.canvas3d;
  const { width: w, height: h } = plan;
  const { pass, grid, off } = prepare(req, plan, env);
  const region = drawnRegion(req.crop, w, h);
  c.commit(true);
  await pass.updateBackground();
  const pixels = await pass.getPixels(SyncRuntimeContext, w, h, {
    ...(region ? { region } : {}),
    maxTargetSize: grid.maxSide,
    overlap: grid.overlap,
    onTile: (done, of) => {
      // the run ends `aborted` (its signal), between tiles
      if (signal.aborted) throw new Error('Aborted');
      env.onTile?.(done, of);
    },
  });
  // JPEG HDR: the same frame in the extended range (rendered again; undefined without half-float images)
  let hdr =
    req.format === 'jpeg-hdr'
      ? (
          await pass.getHdrImagePixels(SyncRuntimeContext, w, h, region, {
            maxTargetSize: grid.maxSide,
            overlap: grid.overlap,
            onTile: () => {
              if (signal.aborted) throw new Error('Aborted');
            },
          })
        )?.array
      : undefined;
  let { data, width, height } = pixels;
  if (isAutoCrop(req.crop)) {
    const transparent = req.transparent ?? env.look.background.transparent;
    const r = autoRegion(
      drawnBox(data, width, height, c, transparent),
      width,
      height,
      req.crop,
      env.config.export.crop,
    );
    data = cropPixels(data, width, r);
    if (hdr) hdr = cropPixels(hdr, width, r);
    width = r.width;
    height = r.height;
  }
  // of one tile too: cancelled before it is written, there is no image
  signal.throwIfAborted();
  // the Legend over the picture as framed (inside a crop)
  if (req.overlays?.legend && env.legends?.length) {
    // the legends drawn in place: the pixels before them kept where the HDR image takes them over
    const before = hdr ? data.slice() : data;
    data = drawLegends(data, width, height, env.legends);
    if (hdr) overlayInto(hdr, before, data);
  }
  const image = await encode(data, width, height, req, hdr, env.noHdr);
  signal.throwIfAborted();
  return { image, width, height, tiles: pixels.grid.tiles.length, off };
}

/**
 * A side `[start, start + size)` of a frame `max` long made a multiple of `a`: outward (a pixel more of the frame, at the
 * end, else at the start where the end is the frame's), inward only where the frame is shorter than that (its edge).
 */
function alignSide(start: number, size: number, max: number, a: number): readonly [number, number] {
  const out = Math.ceil(size / a) * a;
  if (out <= max) {
    const end = Math.min(max, start + out);
    return [end - out, out];
  }
  const down = Math.min(max, Math.max(a, Math.floor(max / a) * a));
  return [Math.max(0, Math.min(start, max - down)), down];
}

/**
 * The part of a `width` × `height` frame a frame renderer reads (plugin › Canvas › Image, The frame renderer): a drawn
 * crop's box with its Expand, else the whole frame (an Auto-crop's box would move from frame to frame), its sides made multiples of
 * `align` (an encoder's: even sides for H.264): a crop's outward, the whole frame's inward (`rounded`: a side cut).
 */
export function frameRegion(
  width: number,
  height: number,
  crop: ImageRequest['crop'],
  align = 1,
): ImageRect & { readonly rounded: boolean } {
  const r = drawnRegion(crop, width, height) ?? { x: 0, y: 0, width, height };
  const a = Math.max(1, Math.floor(align));
  const [x, w] = alignSide(r.x, r.width, width, a);
  const [y, h] = alignSide(r.y, r.height, height, a);
  return { x, y, width: w, height: h, rounded: w < r.width || h < r.height };
}

/** A frame renderer's request: an image request whose sides are made multiples of `align` (`frameRegion`). */
export interface FrameRequest extends ImageRequest {
  readonly align?: number;
  /**
   * A draft: what the frame draws, not its light (a video's Auto-crop samples): no multi-sampling, the path tracer
   * off.
   */
  readonly draft?: boolean;
}

/** Frames read one by one with the plan resolved once and the pass prepared once (plugin › Canvas › Image). */
export interface FrameRenderer {
  /** The frames' size: the plan's, or the crop's, made multiples of `align` (`frameRegion`). */
  readonly width: number;
  readonly height: number;
  readonly plan: ExportPlan;
  /** The effects a tiled frame turns off. */
  readonly off: readonly string[];
  /** The scene as it is now, as raw RGBA (`width` × `height`), the overlays drawn in; aborted between tiles. */
  frame(signal?: AbortSignal): Promise<Uint8Array>;
}

/**
 * A frame renderer for a run that holds the export lane (a video): `export.image` per frame would wait behind its own
 * run, and resolve and prepare again each frame. The canvas, the scene and the camera are untouched.
 */
export async function frameRenderer(req: FrameRequest, plan: ExportPlan, env: RenderEnv): Promise<FrameRenderer> {
  const c = env.canvas3d;
  const { pass, grid, off, props } = prepare(req, plan, env);
  const { rounded: _, ...region } = frameRegion(plan.width, plan.height, req.crop, req.align);
  await pass.updateBackground();
  return {
    width: region.width,
    height: region.height,
    plan,
    off,
    async frame(signal) {
      // the pass is shared (a preview's export may run between frames): its props this run's, every frame
      pass.setProps(props);
      c.commit(true);
      const pixels = await pass.getPixels(SyncRuntimeContext, plan.width, plan.height, {
        region,
        maxTargetSize: grid.maxSide,
        overlap: grid.overlap,
        onTile: () => {
          if (signal?.aborted) throw new Error('Aborted');
        },
      });
      // every frame with the Legend when asked (the legends as the run started: a video's themes stay)
      return req.overlays?.legend && env.legends?.length
        ? drawLegends(pixels.data, region.width, region.height, env.legends)
        : pixels.data;
    },
  };
}
