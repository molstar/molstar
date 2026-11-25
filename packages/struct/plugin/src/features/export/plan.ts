/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Resolving an image request (plugin › Canvas › Image, step 1): its size in pixels (a preset, a custom size, a print
// size at a DPI), its crop, its tile grid past the device's render target, the effects a tiled render turns off, the
// memory estimate; or the refusal with the bound. Pure and synchronous: `export.image`'s `check` and its dry run.

import type { CommandRefusal } from '@molstar/ui/commands/types';
import { ImageTiles } from '@molstar/graphics/canvas3d/passes/image-tiles';
import type { CanvasConfig } from '../canvas/config.js';
import type { CanvasLook } from '../canvas/look.js';

export type ImageSizePreset = 'viewport' | 'hd' | 'full-hd' | 'uhd' | '8k';

/** One request for every picture: the screenshot, the preview, a video frame, `StructView.image()`. */
export interface ImageRequest {
  /** Default: the focused view, else 'main'. */
  view?: string;
  /** mm, in: a print size at a DPI (default `config.export.image.dpi`). */
  size: ImageSizePreset | { width: number; height: number; unit?: 'px' | 'mm' | 'in'; dpi?: number };
  /** Fractions of the frame; `auto`: the render's own content box. */
  crop?: 'none' | 'auto' | { x: number; y: number; width: number; height: number };
  /** PNG, WebP; default the look's. */
  transparent?: boolean;
  /** Drawn into the pixels at the frame's resolution. */
  overlays?: { axes?: boolean; scale?: boolean; legend?: boolean };
  /** 'rgba': raw pixels, for an encoder of the host's (video). */
  format?: 'png' | 'jpeg' | 'webp' | 'rgba';
  /** JPEG, WebP. */
  quality?: number;
  signal?: AbortSignal;
}

/** PNG bytes or raw RGBA (`Uint8Array`), JPEG and WebP from the browser's encoder (`Blob`). */
export type ImageResult = Blob | Uint8Array;

/** A dry run of `export.image`: resolved, not rendered. */
export interface ExportPlan {
  width: number;
  height: number;
  /** The tile grid's size; 1 when untiled. */
  tiles: number;
  /** The effects a tiled render turns off. */
  off: readonly string[];
  /** The memory estimate: the frame as RGBA. */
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

/** The overlap tiles need for the look's effects (occlusion's blur, outline's scale), at least the configured floor. */
function overlapOf(look: CanvasLook, floor: number) {
  let px = floor;
  if (look.occlusion.on) px = Math.max(px, 2 * ((look.occlusion.params?.blurKernelSize as number) ?? 15));
  if (look.outline.on) px = Math.max(px, 4 * Math.ceil((look.outline.params?.scale as number) ?? 1));
  return px;
}

/** The effects of the look a tiled render cannot draw (bloom's emissive mode needs the scene: judged at render). */
export function untileableOf(look: CanvasLook): string[] {
  const off: string[] = [];
  if (look.bloom.on && look.bloom.params?.mode !== 'emissive') off.push('bloom');
  if (look.depthOfField.on) off.push('dof');
  if (look.illumination.on) off.push('illumination');
  return off;
}

/** The frame's tile grid: one tile within the device's render target (capped by `config.export.tile.maxTargetPx`). */
export function gridOf(w: number, h: number, env: PlanEnv) {
  const cap = env.config.export.tile.maxTargetPx;
  const device = env.maxTarget ?? Number.POSITIVE_INFINITY;
  const maxSide = cap > 0 ? Math.min(cap, device) : device;
  if (!Number.isFinite(maxSide) || (w <= maxSide && h <= maxSide)) return { tiles: 1, maxSide, overlap: 0 };
  // a tile keeps at least half its side its own
  const overlap = Math.min(overlapOf(env.look, env.config.export.tile.overlapPx), Math.floor(maxSide / 4));
  return { tiles: ImageTiles.grid(w, h, maxSide, overlap).tiles.length, maxSide, overlap };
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
  const crop = req.crop;
  if (crop && typeof crop === 'object') {
    const ok =
      [crop.x, crop.y, crop.width, crop.height].every(Number.isFinite) &&
      crop.x >= 0 &&
      crop.y >= 0 &&
      crop.x + crop.width <= 1 + 1e-9 &&
      crop.y + crop.height <= 1 + 1e-9 &&
      crop.width * w >= minPx &&
      crop.height * h >= minPx;
    if (!ok)
      return refusal(
        'struct.export.bad-crop',
        `A crop is a box inside the frame, at least ${minPx} px a side`,
        'crop',
        {
          minPx,
        },
      );
  }
  const grid = gridOf(w, h, env);
  const off = grid.tiles > 1 ? untileableOf(env.look) : [];
  if (off.length && env.config.export.tile.untileable === 'refuse')
    return refusal('struct.export.untileable', `A tiled image cannot draw ${off.join(', ')}`, 'size', { off });
  return { width: w, height: h, tiles: grid.tiles, off, bytes: w * h * 4 };
}

export function isRefusal(v: ExportPlan | CommandRefusal): v is CommandRefusal {
  return 'code' in v;
}
