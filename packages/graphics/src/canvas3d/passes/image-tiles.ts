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
  /**
   * The period the tiles' rendered parts keep the frame's grids at (`grid`'s `align`, halved where tiles of
   * `maxSide` cannot keep it); 1 for one tile
   */
  readonly align: number;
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
   * The scale a pass at a reduced resolution renders at: `scale` rounded down to a power of two (at most 1), so that its
   * texels are whole frame pixels in a power-of-two grid a tile's aligned origin keeps; one rule for the canvas and
   * images, whole or tiled, so that tiling never changes the look
   */
  export function reducedScale(scale: number): number {
    if (!(scale < 1)) return 1;
    return Math.pow(2, Math.floor(Math.log2(scale) + 1e-9));
  }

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
   * that a screen-space effect (occlusion, outline) sees its neighborhood and the stitched frame has no seams.
   *
   * A rendered part's edges inside the frame are at multiples of `align` (a power of two: the coarsest grid of a pass
   * at a reduced scale, `reducedScale`) from the frame's left and top, or from its bottom with `alignFromBottom` (where
   * a target's texels start: its top-left on WebGPU, its bottom-left on WebGL), widening the overlap by less than
   * `align`: a reduced target's texels are the whole frame's. Where tiles of `maxSide` cannot keep `align`, it is
   * halved.
   */
  export function grid(
    width: number,
    height: number,
    maxSide: number,
    overlap: number,
    align = 1,
    alignFromBottom = false,
  ): ImageTileGrid {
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
        align: 1,
        tiles: [{ column: 0, row: 0, inner: whole, outer: whole }],
      };
    }
    // the steps are multiples of the alignment; a rendered part widens by less than it on each side
    const stepFor = (a: number) => Math.floor((maxSide - 2 * overlap - 2 * (a - 1)) / a) * a;
    let a = Math.max(1, align);
    let step = stepFor(a);
    while (a > 1 && step < a) {
      a /= 2;
      step = stepFor(a);
    }
    if (step < 1) throw new Error(`ImageTiles: an overlap of ${overlap} leaves no tile within ${maxSide}`);
    const columns = Math.ceil(width / step);
    const rows = Math.ceil(height / step);
    const tiles: ImageTile[] = [];
    for (let row = 0; row < rows; ++row) {
      for (let column = 0; column < columns; ++column) {
        // y counted from where the alignment starts, flipped to the top-left at the end
        const x = column * step;
        const y = row * step;
        const w = Math.min(step, width - x);
        const h = Math.min(step, height - y);
        const ox = Math.max(0, Math.floor((x - overlap) / a) * a);
        const oy = Math.max(0, Math.floor((y - overlap) / a) * a);
        const ox1 = Math.min(width, Math.ceil((x + w + overlap) / a) * a);
        const oy1 = Math.min(height, Math.ceil((y + h + overlap) / a) * a);
        const iy = alignFromBottom ? height - y - h : y;
        const oyTop = alignFromBottom ? height - oy1 : oy;
        tiles.push({
          column,
          row: alignFromBottom ? rows - 1 - row : row,
          inner: { x, y: iy, width: w, height: h },
          outer: { x: ox, y: oyTop, width: ox1 - ox, height: oy1 - oy },
        });
      }
    }
    if (alignFromBottom) tiles.sort((p, q) => p.row - q.row || p.column - q.column);
    return { width, height, columns, rows, maxSide, overlap, align: a, tiles };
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
   * into `out`, RGBA pixels of `region` of the frame (rows top to bottom)
   */
  export function blit(
    out: Uint8Array,
    region: ImageRect,
    pixels: Uint8Array,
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
