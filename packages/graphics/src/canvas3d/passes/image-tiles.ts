/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/** A rectangle in an image's pixels (window coordinates: top-left origin, y down) */
export interface ImageRect {
  readonly x: number;
  readonly y: number;
  readonly width: number;
  readonly height: number;
}

/** One tile of a frame: the part it contributes (`inner`) and the part it renders (`outer`: `inner` and its overlap) */
export interface ImageTile {
  readonly column: number;
  readonly row: number;
  readonly inner: ImageRect;
  readonly outer: ImageRect;
}

/** A frame split into tiles no side of which, overlap included, exceeds the render target's limit */
export interface ImageTileGrid {
  readonly width: number;
  readonly height: number;
  readonly columns: number;
  readonly rows: number;
  /** each side of a tile's `outer` is at most this */
  readonly maxSide: number;
  readonly overlap: number;
  readonly tiles: readonly ImageTile[];
}

/** Where a frame's camera is, for the screen reach of effects measured in world units */
export interface TileView {
  /** From the camera to its target */
  readonly distance: number;
  /** The camera's radius about its target (the near clipping follows it) */
  readonly radius: number;
  /** The near plane's distance */
  readonly near: number;
  /** Radians, vertical */
  readonly fov: number;
  readonly mode: 'perspective' | 'orthographic';
  /** The frame's height in pixels */
  readonly frameHeight: number;
}

/** The screen-space effects' parameters that decide how far they reach */
export interface TileEffects {
  readonly occlusion?: {
    readonly radius: number;
    readonly multiScale?: {
      readonly name: string;
      readonly params?: { readonly levels?: readonly { radius: number }[] };
    };
    readonly blurKernelSize: number;
    readonly resolutionScale: number;
  };
  readonly shadow?: { readonly maxDistance: number };
  readonly outline?: { readonly scale: number };
}

export namespace ImageTiles {
  /**
   * Pixels per world unit at the nearest depth drawn (the near plane, or the camera's radius short of its target):
   * what an effect's world-space reach covers on screen at its widest
   */
  export function pixelsPerUnit(v: TileView): number {
    const half = Math.tan(v.fov / 2);
    const depth = v.mode === 'orthographic' ? v.distance : Math.max(v.near, v.distance - v.radius, 1e-3);
    return v.frameHeight / (2 * half * depth);
  }

  /**
   * How far each effect on reads past a pixel, in pixels of the frame: occlusion's sample radius (2^radius, the largest
   * level when multi-scale) projected and its blur at its resolution; shadow's ray march (its maximum distance)
   * projected; outline's scale
   */
  export function reach(effects: TileEffects, ppu: number): { occlusion?: number; shadow?: number; outline?: number } {
    const out: { occlusion?: number; shadow?: number; outline?: number } = {};
    const o = effects.occlusion;
    if (o) {
      const levels = o.multiScale?.name === 'on' ? (o.multiScale.params?.levels ?? []) : [];
      const r = Math.max(o.radius, ...levels.map((l) => l.radius));
      out.occlusion = Math.ceil(Math.pow(2, r) * ppu + o.blurKernelSize / Math.max(o.resolutionScale, 0.1));
    }
    if (effects.shadow) out.shadow = Math.ceil(effects.shadow.maxDistance * ppu);
    if (effects.outline) out.outline = 4 * Math.ceil(effects.outline.scale);
    return out;
  }

  /** The widest overlap a tile of `maxSide` takes: a quarter of it stays its own */
  export function maxOverlap(maxSide: number) {
    return Math.floor((maxSide * 3) / 8);
  }

  /**
   * The tile grid of a `width` × `height` frame rendered on targets of at most `maxSide` a side: one tile when the frame
   * fits, else tiles whose rendered part reaches `overlap` pixels past their own on every side inside the frame, so
   * that a screen-space effect (occlusion, outline) sees its neighborhood and the stitched frame has no seams
   */
  export function grid(width: number, height: number, maxSide: number, overlap: number): ImageTileGrid {
    if (!(width > 0 && height > 0)) throw new Error(`ImageTiles: a frame of ${width} × ${height}`);
    if (width <= maxSide && height <= maxSide) {
      const whole = { x: 0, y: 0, width, height };
      return {
        width,
        height,
        columns: 1,
        rows: 1,
        maxSide,
        overlap: 0,
        tiles: [{ column: 0, row: 0, inner: whole, outer: whole }],
      };
    }
    const step = maxSide - 2 * overlap;
    if (step < 1) throw new Error(`ImageTiles: an overlap of ${overlap} leaves no tile within ${maxSide}`);
    const columns = Math.ceil(width / step);
    const rows = Math.ceil(height / step);
    const tiles: ImageTile[] = [];
    for (let row = 0; row < rows; ++row) {
      for (let column = 0; column < columns; ++column) {
        const x = column * step;
        const y = row * step;
        const w = Math.min(step, width - x);
        const h = Math.min(step, height - y);
        const ox = Math.max(0, x - overlap);
        const oy = Math.max(0, y - overlap);
        const ox1 = Math.min(width, x + w + overlap);
        const oy1 = Math.min(height, y + h + overlap);
        tiles.push({
          column,
          row,
          inner: { x, y, width: w, height: h },
          outer: { x: ox, y: oy, width: ox1 - ox, height: oy1 - oy },
        });
      }
    }
    return { width, height, columns, rows, maxSide, overlap, tiles };
  }

  /** The part of `a` inside `b`, undefined when they do not meet */
  export function intersect(a: ImageRect, b: ImageRect): ImageRect | undefined {
    const x = Math.max(a.x, b.x);
    const y = Math.max(a.y, b.y);
    const x1 = Math.min(a.x + a.width, b.x + b.width);
    const y1 = Math.min(a.y + a.height, b.y + b.height);
    return x1 > x && y1 > y ? { x, y, width: x1 - x, height: y1 - y } : undefined;
  }

  /**
   * Copies the part `rect` (frame pixels) of a tile's RGBA pixels (`pixels`, of the tile's `outer`, rows top to bottom)
   * into `out`, RGBA pixels of `region` of the frame (rows top to bottom); bytes or floats (an HDR image)
   */
  export function blit<T extends Uint8Array | Float32Array>(
    out: T,
    region: ImageRect,
    pixels: T,
    outer: ImageRect,
    rect: ImageRect,
  ): void {
    const rowBytes = rect.width * 4;
    for (let j = 0; j < rect.height; ++j) {
      const y = rect.y + j;
      const src = ((y - outer.y) * outer.width + (rect.x - outer.x)) * 4;
      const dst = ((y - region.y) * region.width + (rect.x - region.x)) * 4;
      out.set(pixels.subarray(src, src + rowBytes), dst);
    }
  }
}
