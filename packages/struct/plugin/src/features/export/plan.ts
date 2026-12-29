/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// Resolving an image request (plugin › Canvas › Image, step 1): its size in pixels (a preset, a custom size, a print
// size at a DPI), its crop, its tile grid past the device's render target, the effects a tiled render turns off, the
// memory estimate; or the refusal with the bound. Pure and synchronous: `export.image`'s `check` and its dry run.

import type { CommandRefusal } from '@molstar/ui/commands/types';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { CanvasEffect } from '@molstar/graphics/canvas3d/effects/effect-list';
import { chainReach, illuminationReach } from '@molstar/graphics/canvas3d/effects/reach';
import { IlluminationParams } from '@molstar/graphics/canvas3d/passes/params';
import { ImageTiles, type TileView } from '@molstar/graphics/canvas3d/passes/image-tiles';
import { pictureFormat } from '@molstar/ui/picture/format';
import { CanvasMaxSide, lengthPixels, mostDpi, type PictureSize, sizeProblem } from '@molstar/ui/picture/size';
import type { CanvasConfig, ImageSizeName } from '../canvas/config.js';
import type { CanvasLook } from '../canvas/look.js';

export type ImageSizePreset = ImageSizeName;

/** One request for every picture: the screenshot, the preview, a video frame, `StructView.image()`. */
export interface ImageRequest {
  /** Default: the focused view, else 'main'. */
  view?: string;
  /** mm, in: a print size at a DPI (default `config.export.image.dpi`). */
  size: ImageSizePreset | { width: number; height: number; unit?: 'px' | 'mm' | 'in'; dpi?: number };
  /**
   * Fractions of the frame; `auto`: the render's own content box. `expand`: frame pixels added on each side (default
   * 0), kept inside the frame: `{ auto: true, expand }` for Auto-crop's.
   */
  crop?: 'none' | 'auto' | DrawnCrop | AutoCrop;
  /** PNG, WebP; default the look's. */
  transparent?: boolean;
  /** Drawn into the pixels at the frame's resolution. */
  overlays?: { axes?: boolean; scale?: boolean; legend?: boolean };
  /**
   * 'rgba': raw pixels, for an encoder of the host's (video). 'jpeg-hdr': a JPEG with a gain map (v5's JPEG HDR): the
   * standard image, and the light above white kept for an HDR screen; a plain JPEG where nothing is brighter than white
   * or the device has no half-float images (`struct.export.no-hdr`).
   */
  format?: 'png' | 'jpeg' | 'webp' | 'rgba' | 'jpeg-hdr';
  /** JPEG, WebP, JPEG HDR; default `DefaultImageQuality` (v5's 0.9). */
  quality?: number;
  /**
   * JPEG HDR: the most light above white kept, a multiple of white (1.5–16; default `DefaultHdrHeadroom`, v5's 4: two
   * stops); brighter light is clipped.
   */
  headroom?: number;
  /**
   * The path tracer, when the look's illumination is on (v5's screenshot option): `extraIterations` doubles its
   * iterations that many times over the canvas's (0–5; none: `config.illumination.exportIterations`).
   */
  illumination?: { extraIterations?: number };
  /**
   * The frame rendered past its edges, so that the effects reading there (occlusion, shadows, outlines, bloom) see what
   * lies outside the view (the engine's `ImageParams.guardBand`): `auto` as far as they reach; default
   * `config.export.image.guardBand`.
   */
  guardBand?: 'off' | 'auto';
  signal?: AbortSignal;
}

/** A drawn crop: a box in fractions of the frame, `expand` frame pixels a side around it. */
export interface DrawnCrop {
  x: number;
  y: number;
  width: number;
  height: number;
  expand?: number;
}

/** Auto-crop with `expand` frame pixels a side around its box. */
export interface AutoCrop {
  auto: true;
  expand?: number;
}

/** Whether a request's crop is Auto-crop (`auto`, or with its margin). */
export function isAutoCrop(crop: ImageRequest['crop']): crop is 'auto' | AutoCrop {
  return crop === 'auto' || (typeof crop === 'object' && 'auto' in crop && crop.auto === true);
}

/** A request's drawn box, or none (no crop, Auto-crop). */
export function drawnCrop(crop: ImageRequest['crop']): DrawnCrop | undefined {
  return typeof crop === 'object' && !('auto' in crop) ? crop : undefined;
}

/** The frame pixels a crop adds on each side (whole pixels; 0 when none). */
export function cropExpand(crop: ImageRequest['crop']): number {
  const e = typeof crop === 'object' ? crop.expand : undefined;
  return e !== undefined && Number.isFinite(e) && e > 0 ? Math.round(e) : 0;
}

/** PNG bytes or raw RGBA (`Uint8Array`), JPEG and WebP from the browser's encoder (`Blob`). */
export type ImageResult = Blob | Uint8Array;

/** JPEG HDR's headroom when the request gives none (v5's `HdrHeadroomParam`). */
export const DefaultHdrHeadroom = 4;

/** A dry run of `export.image`: resolved, not rendered. */
export interface ExportPlan {
  width: number;
  height: number;
  /** The tile grid's size; 1 when untiled. */
  tiles: number;
  /** The effects a tiled render turns off. */
  off: readonly string[];
  /** The memory estimate: the export's peak (`peakBytes`). */
  bytes: number;
}

/** What resolving reads besides the request. */
export interface PlanEnv {
  readonly config: CanvasConfig;
  readonly look: CanvasLook;
  /** The view's size; none headless (`config.camera.headlessSize`). */
  readonly viewSize?: readonly [number, number];
  /** The device's render target side; none headless before a view (no tiles counted). */
  readonly maxTarget?: number;
  /** The view's camera (`fov` in radians): what effects in world units reach on screen. */
  readonly camera?: Omit<TileView, 'frameHeight'>;
  /** The device's pixels per CSS pixel: effects sized in CSS pixels (an outline) reach by it; 1 where absent. */
  readonly pixelRatio?: number;
  /** The scale the view is shown at (`Canvas3D.shownScale`); 1 where absent. */
  readonly shownScale?: number;
  /** The effects the canvas lists: what reaches past a tile, none else. */
  readonly effects: readonly CanvasEffect[];
  /** Whether the canvas's context has the illumination pass. */
  readonly traces: boolean;
}

/** The frame in pixels; for a print size, the most dots an inch it can have. */
function framePixels(req: ImageRequest, env: PlanEnv): { w: number; h: number; maxDpi?: () => number } {
  const s = req.size;
  if (typeof s === 'string') {
    if (s === 'viewport') {
      const [w, h] = env.viewSize ?? env.config.camera.headlessSize;
      return { w, h };
    }
    const [w, h] = env.config.export.image.sizes[s] ?? [Number.NaN, Number.NaN];
    return { w, h };
  }
  const unit = s.unit ?? 'px';
  if (unit === 'px') return { w: Math.round(s.width), h: Math.round(s.height) };
  const dpi = s.dpi ?? env.config.export.image.dpi;
  return {
    w: lengthPixels(s.width, unit, dpi),
    h: lengthPixels(s.height, unit, dpi),
    maxDpi: () =>
      mostDpi(
        { width: s.width, height: s.height, unit, dpi },
        { minSide: env.config.export.crop.minPx, maxPixels: env.config.export.image.maxPixels },
      ),
  };
}

/** The frame a request asks for, pixels, whether or not it can be made; none for no size at all. */
export function frameSize(req: ImageRequest, env: PlanEnv): PictureSize | undefined {
  const { w, h } = framePixels(req, env);
  return w > 0 && h > 0 && Number.isFinite(w * h) ? { width: w, height: h } : undefined;
}

const refusal = (code: string, message: string, field: string, data: object): CommandRefusal => ({
  message,
  code,
  field,
  data,
});

/** Illumination's reach (the engine's `illuminationReach`), where the look's is on */
function illuminationOf(look: CanvasLook, ppu: number) {
  if (!look.illumination.on) return undefined;
  return illuminationReach({ ...PD.getDefaultValues(IlluminationParams), ...look.illumination.params }, ppu);
}

/** The look's effects by their post-processing ids (the engine's), each on with its params over the defaults. */
const LookEffects = [
  ['occlusion', 'occlusion'],
  ['shadow', 'shadow'],
  ['outline', 'outline'],
  ['dof', 'depthOfField'],
  ['bloom', 'bloom'],
  ['glowLight', 'glowLight'],
] as const;

function postprocessingOf(look: CanvasLook, effects: readonly CanvasEffect[]) {
  const values: { enabled: boolean; [id: string]: unknown } = { enabled: true };
  for (const [id, key] of LookEffects) {
    const e = look[key];
    const effect = effects.find((d) => d.id === id);
    // bloom's emissive mode draws only with something emissive: judged at render, with the scene
    if (!e?.on || !effect || (id === 'bloom' && (e.params?.mode ?? 'emissive') === 'emissive')) continue;
    const on = (effect.param as PD.Mapped<any>).map('on') as PD.Group<any>;
    values[id] = { name: 'on', params: { ...PD.getDefaultValues(on.params), ...e.params } };
  }
  return values;
}

/**
 * The frame's tile grid: one tile within the device's render target (capped by `config.export.tile.maxTargetPx`); past
 * it, tiles overlapping by the effects' reach at the camera (the engine's `chainReach`; `config.export.tile.overlapPx`
 * the floor). An effect that reaches past the overlap's budget (an eighth of the target, `ImageTiles.tileBudget`)
 * reads the frame's context where it can (occlusion, shadows, illumination's paths: `traced`, the context keeping its
 * tracing input); bloom past what a tile can overlap (a quarter of it stays its own: `maxOverlap`), its levels gathered
 * from the tiles; the others, past that, cannot tile at this zoom: they are `off`, the others' reach the overlap. The guard band (`guardBand`, the request's or `config.export.image.guardBand`: `auto`, `band` frame pixels a side, the effects'
 * whole reach, at most an eighth of the longer side): the frame rendered past its edges (one tile only where it fits
 * with it), the context's depths (`contextScale`, else 0) covering `contextGuard` past them where an effect reaches
 * farther (`ImageTiles.context`). The engine rounds the band up to its passes' grids: an estimate.
 */
export function gridOf(w: number, h: number, env: PlanEnv, guardBand = env.config.export.image.guardBand) {
  const cap = env.config.export.tile.maxTargetPx;
  const device = env.maxTarget ?? Number.POSITIVE_INFINITY;
  const maxSide = cap > 0 ? Math.min(cap, device) : device;
  const none = { off: [] as string[], contextScale: 0, contextGuard: 0, band: 0, frameLevels: false, traced: false };
  if (!Number.isFinite(maxSide)) return { tiles: 1, maxSide, overlap: 0, ...none };
  const c = env.camera;
  const view = {
    ppu: c ? ImageTiles.pixelsPerUnit({ ...c, frameHeight: h }) : 0,
    pixelRatio: env.pixelRatio ?? 1,
    frameWidth: w,
    frameHeight: h,
    // multi-scale occlusion's levels count the canvas's CSS pixels (the view's size as laid out), its drawing buffer
    // the device's; its samples nearer the camera reach farther
    canvasHeight: ImageTiles.laidOutHeight(
      (env.viewSize ?? env.config.camera.headlessSize)[1] * (env.pixelRatio ?? 1),
      env.shownScale ?? 1,
    ),
    fov: c?.mode === 'perspective' ? c.fov : 0,
  };
  const most = ImageTiles.maxOverlap(maxSide);
  const values = postprocessingOf(env.look, env.effects);
  const ill = env.traces ? illuminationOf(env.look, view.ppu) : undefined;
  const banded = guardBand === 'auto';
  const full = chainReach(env.effects, values, view, 0);
  const illFull = ill ? Math.max(full.overlap - full.chain, ill.paths + ill.denoise) + full.chain : 0;
  const band = banded ? Math.min(Math.max(full.overlap, illFull), ImageTiles.maxGuard(w, h)) : 0;
  const whole = w + 2 * band <= maxSide && h + 2 * band <= maxSide;
  if (whole && !banded) return { tiles: 1, maxSide, overlap: 0, ...none };
  const off: string[] = [];
  if (!whole) {
    const first = chainReach(env.effects, values, view, 0, undefined, most);
    for (const [id, px] of Object.entries(first.reaches)) if (px > most) off.push(id);
    for (const id of off) values[id] = { name: 'off', params: {} };
  }
  // past the budget (an eighth of the target, raised to what the tiles overlap anyway: `ImageTiles.tileBudget`) an
  // effect reads the context's one render; bloom's levels, gathered from the tiles, past what a tile can overlap
  const floor = env.config.export.tile.overlapPx;
  const reachAt = (budget: number) => {
    const reach = chainReach(env.effects, values, view, 0, undefined, budget, most);
    // illumination's paths past what the chain leaves of the budget read the context, its denoise in the tile
    const illTiled = ill && ill.paths + ill.denoise > budget - reach.chain;
    const illOwn = ill ? (illTiled ? ill.denoise + 1 : ill.paths + ill.denoise) : 0;
    return { reach, illTiled, own: Math.max(reach.overlap - reach.chain, illOwn) + reach.chain };
  };
  const { reach, illTiled, own } = reachAt(ImageTiles.tileBudget(maxSide, (b) => Math.max(floor, reachAt(b).own)));
  // bloom keeps the frame's coarser levels, gathered by a first pass over the tiles; the others read its depths, as
  // does an effect reading past the frame's band
  const frameLevels = !whole && reach.context.includes('bloom');
  const guard = banded ? Math.max(reach.guard, ill?.paths ?? 0) : 0;
  const depths = guard > band || (!whole && (!!illTiled || reach.context.some((id) => id !== 'bloom')));
  const context = depths ? ImageTiles.context(w, h, maxSide, guard) : { scale: 0, guard: 0 };
  // with illumination, the context keeps its tracing input too
  const traced = depths && !!ill;
  const rest = { off, contextScale: context.scale, contextGuard: context.guard, band, frameLevels, traced };
  if (whole) return { tiles: 1, maxSide, overlap: 0, ...rest };
  const overlap = Math.min(Math.max(floor, own), most);
  const tiles = ImageTiles.grid(w, h, maxSide, overlap, 1, false, band).tiles.length;
  return { tiles, maxSide, overlap, ...rest };
}

/**
 * The memory the export holds at its peak, in bytes (plugin › Canvas › Image, Memory): the frame as RGBA; a tile's
 * read-back beside it when tiled or with a guard band (the frame and its band), and the frame's context where an
 * effect reads it (its two depths over the frame and its guard band, 4 bytes a texel each, with illumination its
 * tracing input, 16 more; bloom's frame levels, at
 * most a sixteenth of the frame's texels at 8 bytes, a third more for the coarser; the band's too); an auto crop's
 * copy; for PNG the filtered rows and the deflate's buffer. Streaming the crop and the rows would bring it to about the
 * frame (TODO).
 */
export function peakBytes(
  w: number,
  h: number,
  req: ImageRequest,
  grid: {
    tiles: number;
    maxSide: number;
    contextScale?: number;
    contextGuard?: number;
    band?: number;
    frameLevels?: boolean;
    traced?: boolean;
  },
) {
  const frame = w * h * 4;
  const g = 2 * (grid.contextGuard ?? 0);
  const [cw, ch] = grid.contextScale ? ImageTiles.contextSize(w + g, h + g, grid.contextScale) : [0, 0];
  // a tile's read-back (the whole frame and its band where one)
  const b = 2 * (grid.band ?? 0);
  const read = grid.tiles > 1 || b > 0 ? Math.min(grid.maxSide, w + b) * Math.min(grid.maxSide, h + b) * 4 : 0;
  // the context's two depths, and with illumination its tracing input (colour as half floats, normals, thickness)
  const tile = read + cw * ch * (grid.traced ? 24 : 8);
  const frameLevels = grid.frameLevels ? Math.ceil((((w + b) * (h + b)) / 16) * 8 * (4 / 3)) : 0;
  const crop = isAutoCrop(req.crop) ? frame : 0;
  const format = req.format ?? 'png';
  const rows = (w * 4 + 1) * h;
  const png = format === 'png' ? rows + 50 + Math.floor(rows * 1.1) : format === 'rgba' ? 0 : frame;
  // JPEG HDR: the frame again as floats (and a tile of them), its crop, the gain map and its log2 gains
  const hdr = format === 'jpeg-hdr' ? (frame + tile + crop) * 4 + frame + w * h * 12 : 0;
  return frame + tile + frameLevels + crop + png + hdr;
}

/**
 * A format that cannot hold the image (a WebP's sides are 14 bits, a JPEG's a canvas's), refused before anything
 * renders. Auto-crop's size is known only once rendered: not asked.
 */
function pastFormat(req: ImageRequest, w: number, h: number, expand: number): CommandRefusal | undefined {
  const { format } = req;
  if (!format || format === 'png' || format === 'rgba' || isAutoCrop(req.crop)) return undefined;
  const { label, maxSide } = pictureFormat(format);
  const most = Math.min(maxSide, CanvasMaxSide);
  const crop = drawnCrop(req.crop) ?? { x: 0, y: 0, width: 1, height: 1 };
  const side = (at: number, length: number, of: number) =>
    Math.round(Math.min(of, (at + length) * of + expand)) - Math.round(Math.max(0, at * of - expand));
  const width = side(crop.x, crop.width, w);
  const height = side(crop.y, crop.height, h);
  if (!sizeProblem({ width, height }, { minSide: 0, maxSide: most })) return undefined;
  return refusal(
    'struct.export.too-large',
    `${label} holds at most ${most} px a side, not ${width} × ${height}: use PNG`,
    'format',
    { maxSide: most, width, height },
  );
}

/** Why a format cannot be written here: JPEG and WebP are the platform's to encode (a browser's, not Node's). */
export function noEncoder(format: ImageRequest['format'] = 'png'): string | undefined {
  if (format === 'png' || format === 'rgba' || 'OffscreenCanvas' in globalThis) return undefined;
  return `No ${format.toUpperCase()} encoder here: use png or rgba`;
}

/** The request resolved, or why not (an `invalid` run's refusal with the bound). */
export function resolvePlan(req: ImageRequest, env: PlanEnv): ExportPlan | CommandRefusal {
  const { maxPixels, sizes } = env.config.export.image;
  const minPx = env.config.export.crop.minPx;
  if (typeof req.size === 'string' && req.size !== 'viewport' && !(req.size in sizes))
    return refusal('struct.export.bad-size', `No image size "${req.size}"`, 'size', {
      allowed: ['viewport', ...Object.keys(sizes)],
    });
  const { w, h, maxDpi: most } = framePixels(req, env);
  const problem = sizeProblem({ width: w, height: h }, { minSide: minPx, maxPixels });
  if (problem === 'small')
    return refusal('struct.export.bad-size', `An image is at least ${minPx} px a side`, 'size', { minPx });
  if (problem) {
    const maxDpi = most?.();
    return refusal(
      'struct.export.too-large',
      `${w} × ${h} is past the bound of ${maxPixels} pixels${maxDpi ? ` (at most ${maxDpi} DPI)` : ''}`,
      'size',
      { maxPixels, pixels: w * h, ...(maxDpi ? { maxDpi } : {}) },
    );
  }
  // an Expand of 0 or more pixels; a drawn box inside the frame, at least `minPx` a side
  const expand = typeof req.crop === 'object' ? (req.crop.expand ?? 0) : 0;
  if (!(Number.isFinite(expand) && expand >= 0))
    return refusal('struct.export.bad-crop', `Expand is a number of pixels, 0 or more, not ${expand}`, 'crop', {
      expand,
    });
  const crop = drawnCrop(req.crop);
  const ok =
    !crop ||
    ([crop.x, crop.y, crop.width, crop.height].every(Number.isFinite) &&
      crop.x >= 0 &&
      crop.y >= 0 &&
      crop.x + crop.width <= 1 + 1e-9 &&
      crop.y + crop.height <= 1 + 1e-9 &&
      crop.width * w >= minPx &&
      crop.height * h >= minPx);
  if (!ok)
    return refusal('struct.export.bad-crop', `A crop is a box inside the frame, at least ${minPx} px a side`, 'crop', {
      minPx,
    });
  const past = pastFormat(req, w, h, expand);
  if (past) return past;
  const grid = gridOf(w, h, env, guardBandOf(req, env));
  // what reaches past a tile's overlap at this zoom and reads no context: turned off for the render, one warning
  const off = grid.tiles > 1 ? grid.off : [];
  return { width: w, height: h, tiles: grid.tiles, off, bytes: peakBytes(w, h, req, grid) };
}

/** The request's guard band, else the config's. */
export function guardBandOf(req: ImageRequest, env: PlanEnv) {
  return req.guardBand ?? env.config.export.image.guardBand;
}

export function isRefusal(v: ExportPlan | CommandRefusal): v is CommandRefusal {
  return 'code' in v;
}

/** A JPEG's or WebP's quality when a request gives none: v5's screenshot default (`ViewportScreenshotHelper`). */
export const DefaultImageQuality = 0.9;
