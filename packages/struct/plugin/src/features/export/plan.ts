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
import { ImageTiles, type TileEffects, type TileView } from '@molstar/graphics/canvas3d/passes/image-tiles';
import type { CanvasConfig } from '../canvas/config.js';
import type { CanvasLook } from '../canvas/look.js';

export type ImageSizePreset = 'viewport' | 'hd' | 'full-hd' | 'uhd' | '8k';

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
   * The path tracer, when the look's illumination is on (v5's screenshot options): `extraIterations` doubles its
   * iterations that many times over the canvas's (0–5; none: `config.illumination.exportIterations`),
   * `targetIterationTimeMs` the time an iteration may take (100–3,000).
   */
  illumination?: { extraIterations?: number; targetIterationTimeMs?: number };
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
}

const MmPerIn = 25.4;

/** The frame in pixels, the DPI a print size was converted at. */
function framePixels(req: ImageRequest, env: PlanEnv): { w: number; h: number; dpi?: number } {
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
  const k = unit === 'mm' ? dpi / MmPerIn : dpi;
  return { w: Math.round(s.width * k), h: Math.round(s.height * k), dpi };
}

const refusal = (code: string, message: string, field: string, data: object): CommandRefusal => ({
  message,
  code,
  field,
  data,
});

/** The effects of the look a tiled render cannot draw (bloom's emissive mode needs the scene: judged at render). */
export function untileableOf(look: CanvasLook): string[] {
  const off: string[] = [];
  if (look.bloom.on && look.bloom.params?.mode !== 'emissive') off.push('bloom');
  if (look.depthOfField.on) off.push('dof');
  if (look.illumination.on) off.push('illumination');
  return off;
}

/** The look's screen-space effects on, by what decides their reach (the engine's params). */
function effectsOf(look: CanvasLook): TileEffects {
  const p = (e: { on: boolean; params?: object }) => (e.on ? (e.params as never) : undefined);
  const occlusion = p(look.occlusion);
  const shadow = p(look.shadow);
  const outline = p(look.outline);
  return { ...(occlusion ? { occlusion } : {}), ...(shadow ? { shadow } : {}), ...(outline ? { outline } : {}) };
}

/**
 * The frame's tile grid: one tile within the device's render target (capped by `config.export.tile.maxTargetPx`); past
 * it, tiles overlapping by each effect's reach at the camera (`config.export.tile.overlapPx` the floor). An effect that
 * reaches past what a tile can overlap (a quarter of it stays its own) cannot tile at this zoom: it is `off`.
 */
export function gridOf(w: number, h: number, env: PlanEnv) {
  const cap = env.config.export.tile.maxTargetPx;
  const device = env.maxTarget ?? Number.POSITIVE_INFINITY;
  const maxSide = cap > 0 ? Math.min(cap, device) : device;
  if (!Number.isFinite(maxSide) || (w <= maxSide && h <= maxSide))
    return { tiles: 1, maxSide, overlap: 0, off: [] as string[] };
  const c = env.camera;
  const ppu = c ? ImageTiles.pixelsPerUnit({ ...c, frameHeight: h }) : 0;
  const most = ImageTiles.maxOverlap(maxSide);
  const off: string[] = [];
  let overlap = Math.min(env.config.export.tile.overlapPx, most);
  for (const [effect, px] of Object.entries(ImageTiles.reach(effectsOf(env.look), ppu))) {
    if (px > most) off.push(effect);
    else overlap = Math.max(overlap, px);
  }
  return { tiles: ImageTiles.grid(w, h, maxSide, overlap).tiles.length, maxSide, overlap, off };
}

/**
 * The memory the export holds at its peak, in bytes (plugin › Canvas › Image, Memory): the frame as RGBA; a tile's
 * read-back beside it when tiled; an auto crop's copy; for PNG the filtered rows and the deflate's buffer. Streaming
 * the crop and the rows would bring it to about the frame (TODO).
 */
export function peakBytes(w: number, h: number, req: ImageRequest, grid: { tiles: number; maxSide: number }) {
  const frame = w * h * 4;
  const tile = grid.tiles > 1 ? Math.min(grid.maxSide, w) * Math.min(grid.maxSide, h) * 4 : 0;
  const crop = isAutoCrop(req.crop) ? frame : 0;
  const format = req.format ?? 'png';
  const rows = (w * 4 + 1) * h;
  const png = format === 'png' ? rows + 50 + Math.floor(rows * 1.1) : format === 'rgba' ? 0 : frame;
  // JPEG HDR: the frame again as floats (and a tile of them), its crop, the gain map and its log2 gains
  const hdr = format === 'jpeg-hdr' ? (frame + tile + crop) * 4 + frame + w * h * 12 : 0;
  return frame + tile + crop + png + hdr;
}

/** The request resolved, or why not (an `invalid` run's refusal with the bound). */
export function resolvePlan(req: ImageRequest, env: PlanEnv): ExportPlan | CommandRefusal {
  const { maxPixels, sizes } = env.config.export.image;
  const minPx = env.config.export.crop.minPx;
  if (typeof req.size === 'string' && req.size !== 'viewport' && !(req.size in sizes))
    return refusal('struct.export.bad-size', `No image size "${req.size}"`, 'size', {
      allowed: ['viewport', ...Object.keys(sizes)],
    });
  const { w, h, dpi } = framePixels(req, env);
  if (!(Number.isFinite(w) && Number.isFinite(h)) || w < minPx || h < minPx)
    return refusal('struct.export.bad-size', `An image is at least ${minPx} px a side`, 'size', { minPx });
  if (w * h > maxPixels) {
    const maxDpi = dpi ? Math.floor(dpi * Math.sqrt(maxPixels / (w * h))) : undefined;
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
  const grid = gridOf(w, h, env);
  const off = grid.tiles > 1 ? [...untileableOf(env.look), ...grid.off] : [];
  if (off.length && env.config.export.tile.untileable === 'refuse')
    return refusal('struct.export.untileable', `A tiled image cannot draw ${off.join(', ')}`, 'size', { off });
  return { width: w, height: h, tiles: grid.tiles, off, bytes: peakBytes(w, h, req, grid) };
}

export function isRefusal(v: ExportPlan | CommandRefusal): v is CommandRefusal {
  return 'code' in v;
}

/** A JPEG's or WebP's quality when a request gives none: v5's screenshot default (`ViewportScreenshotHelper`). */
export const DefaultImageQuality = 0.9;
