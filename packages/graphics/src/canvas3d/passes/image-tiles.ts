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
  /**
   * The guard band: frame pixels the tiles on the frame's edges render past it (`grid`'s `band`, rounded up to `align`),
   * an outer rect reaching from `-band` to the frame's size plus `band`; 0 for none
   */
  readonly band: number;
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

export namespace ImageTiles {
  /**
   * The height a view drawn `drawnHeight` pixels high has where shown as laid out, `shownScale` the scale it is shown at
   * (`Canvas3D.shownScale`): what an image takes its scale by, and its tiles' reach, so that both count alike
   */
  export function laidOutHeight(drawnHeight: number, shownScale: number) {
    return drawnHeight / shownScale;
  }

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
   * The widest overlap a tile of `maxSide` takes: a quarter of it stays its own. Only what reads no context past a tile
   * (outlines, depth of field, the glow light, antialiasing) or a context gathered from the tiles (bloom's levels, a
   * render of every tile) takes it; what reads the context's one render does past `overlapBudget`
   */
  export function maxOverlap(maxSide: number) {
    return Math.floor((maxSide * 3) / 8);
  }

  /**
   * The overlap budget of tiles of `maxSide`: an eighth of it. An effect reaching past it reads the frame's context
   * where its one render covers the reach (occlusion, shadows, illumination's paths): a tile's own share of what it
   * renders is `(S − 2o)² / S²`, 56% at an eighth, 6% at `maxOverlap` (about 9× the renders)
   */
  export function overlapBudget(maxSide: number) {
    return Math.floor(maxSide / 8);
  }

  /**
   * The budget the tiles of `maxSide` take (`overlapBudget`), raised to the overlap they take anyway at it
   * (`overlapAt(budget)`: the effects' reach, its floor; at most `maxOverlap`), so that an effect within what the
   * tiles overlap stays in the tile rather than reading the context
   */
  export function tileBudget(maxSide: number, overlapAt: (budget: number) => number) {
    const budget = overlapBudget(maxSide);
    return Math.max(budget, Math.min(maxOverlap(maxSide), overlapAt(budget)));
  }

  /**
   * The scale of a tiled frame's context (`FrameContext`): the largest power-of-two fraction, at most a half, at which
   * the whole `width` × `height` frame and its guard band (`guard` frame pixels a side, `context`) fit a target of
   * `maxSide` (`contextSize`)
   */
  export function contextScale(width: number, height: number, maxSide: number, guard = 0): number {
    let scale = 0.5;
    while (scale > 1 / 65536 && Math.max(...contextSize(width + 2 * guard, height + 2 * guard, scale)) > maxSide)
      scale /= 2;
    return scale;
  }

  /** The widest guard band of a `width` × `height` frame (`context`): an eighth of its longer side */
  export function maxGuard(width: number, height: number) {
    return Math.floor(Math.max(width, height) / 8);
  }

  /**
   * The context of a `width` × `height` frame (`FrameContext`) for effects reading its depths `guard` frame pixels past
   * it (at most `maxGuard`): its scale (`contextScale`), and the guard band in whole context texels
   */
  export function context(width: number, height: number, maxSide: number, guard: number) {
    let g = Math.min(Math.max(0, guard), maxGuard(width, height));
    let scale = contextScale(width, height, maxSide, g);
    // whole texels of the context: its grid the frame's from its first texel
    g = Math.ceil(g * scale) / scale;
    while (scale > 1 / 65536 && Math.max(...contextSize(width + 2 * g, height + 2 * g, scale)) > maxSide) {
      scale /= 2;
      g = Math.ceil(g * scale) / scale;
    }
    return { scale, guard: g };
  }

  /** The context's size at `scale` (`contextScale`): the frame's sides scaled, rounded up */
  export function contextSize(width: number, height: number, scale: number): [number, number] {
    return [Math.max(1, Math.ceil(width * scale)), Math.max(1, Math.ceil(height * scale))];
  }

  /**
   * The context's view of a `width` × `height` frame at `scale` with a guard band of `guard` frame pixels a side
   * (`context`: whole context texels): its size (`contextSize`, its sides rounded up), `crop` the crop rendering it (in
   * its texels: the frame at its scale, the band's first texel its first, counted from a target's first texel: its
   * top-left, its bottom-left `fromBottom`), `uv` what a frame's uv (from the first texel) maps to the context's by:
   * `uv * [0, 1] + [2, 3]`, `cellUv` the same for the depth levels' cells (`DepthLevels`).
   * The crop is shifted by `(1 - scale) / 2` texels toward the first texel: the context's levels (`DepthLevels.plan`)
   * then read the frame pixels the frame's own levels of the same size read, the pixel at a cell's center, where
   * unshifted they are half a frame pixel off, and a tile's samples past its overlap step against the frame's near its
   * edges. `cellUv` is not shifted (a cell's index is the same in both), `uv` is (a point of the frame is where the
   * context drew it).
   */
  export function contextView(width: number, height: number, scale: number, fromBottom: boolean, guard = 0) {
    const g = guard * scale;
    const [w, h] = contextSize(width + 2 * guard, height + 2 * guard, scale);
    const fullWidth = width * scale;
    const fullHeight = height * scale;
    const o = (1 - scale) / 2;
    return {
      width: w,
      height: h,
      crop: { fullWidth, fullHeight, offsetX: -g - o, offsetY: fromBottom ? fullHeight + g - h + o : -g - o },
      uv: [fullWidth / w, fullHeight / h, (g + o) / w, (g + o) / h] as [number, number, number, number],
      cellUv: [fullWidth / w, fullHeight / h, g / w, g / h] as [number, number, number, number],
    };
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
   *
   * A guard band (`band` frame pixels, rounded up to `bandAlign`, by default `align`, so that it is the same however
   * the frame tiles): the rendered parts on the frame's edges reach past it by the band, so that an effect reads there
   * what lies past the frame (the frame is then one tile only where it fits with its band); the pixels kept are the
   * frame's.
   */
  export function grid(
    width: number,
    height: number,
    maxSide: number,
    overlap: number,
    align = 1,
    alignFromBottom = false,
    band = 0,
    bandAlign = align,
  ): ImageTileGrid {
    if (!(width > 0 && height > 0)) throw new Error(`ImageTiles: a frame of ${width} × ${height}`);
    const whole = { x: 0, y: 0, width, height };
    if (!(band > 0) && width <= maxSide && height <= maxSide) {
      const tiles = [{ column: 0, row: 0, inner: whole, outer: whole }];
      return { width, height, columns: 1, rows: 1, maxSide, overlap: 0, align: 1, band: 0, tiles };
    }
    // the band in whole periods of the frame's grids (`bandAlign`, not halved): the same band however the frame tiles;
    // past a quarter of the target, cut to whole periods of the largest grid within it (the tiled image then differs
    // from the whole one at its edges)
    const ba = Math.max(1, bandAlign);
    let g = band > 0 ? Math.ceil(band / ba) * ba : 0;
    const cap = Math.floor(maxSide / 4);
    if (g > cap) {
      let q = ba;
      while (q > 1 && q > cap) q /= 2;
      g = Math.floor(cap / q) * q;
    }
    if (g > 0) {
      const a = Math.max(1, align);
      if (width + 2 * g <= maxSide && height + 2 * g <= maxSide) {
        const outer = { x: -g, y: -g, width: width + 2 * g, height: height + 2 * g };
        const tiles = [{ column: 0, row: 0, inner: whole, outer }];
        return { width, height, columns: 1, rows: 1, maxSide, overlap: 0, align: a, band: g, tiles };
      }
    }
    // the steps are multiples of the alignment; a rendered part widens by less than it on each side (by the band on the
    // frame's edges)
    const stepFor = (a: number) => Math.floor((maxSide - 2 * Math.max(overlap, g) - 2 * (a - 1)) / a) * a;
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
        // on the frame's edges, the band past it; else the overlap, within the frame and its band
        const ox = x === 0 ? -g : Math.max(-g, Math.floor((x - overlap) / a) * a);
        const oy = y === 0 ? -g : Math.max(-g, Math.floor((y - overlap) / a) * a);
        const ox1 = x + w >= width ? width + g : Math.min(width + g, Math.ceil((x + w + overlap) / a) * a);
        const oy1 = y + h >= height ? height + g : Math.min(height + g, Math.ceil((y + h + overlap) / a) * a);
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
    return { width, height, columns, rows, maxSide, overlap, align: a, band: g, tiles };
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
