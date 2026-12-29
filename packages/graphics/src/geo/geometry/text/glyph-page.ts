/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { TextureChanges } from '../../../gl/renderable/texture-changes.js';
import type { TextureImage } from '../../../gl/renderable/util.js';

/**
 * The size of a page in texels: its width, the rows it starts with and the most it grows to. The most is what every
 * WebGPU device takes. Changed by tests only
 */
export const GlyphPageSize = { width: 4096, height: 512, maxHeight: 8192 };

/** A row of cells of one height, filled from the left */
type Shelf = { readonly y: number; x: number };

/**
 * The glyph cells of every font in one image (`_spec/text.md` §3.1), one byte a texel. It grows by doubling its height:
 * the image stays the same object and the cells stay where they are, so whoever holds it stays right. Cells are packed
 * in shelves, each of one cell height (a font size's line height), next to each other: the space a distance field needs
 * around its glyph is part of the cell.
 */
export class GlyphPage {
  readonly texture: TextureImage<Uint8Array>;

  /** The shelf being filled of each cell height */
  private readonly shelves = new Map<number, Shelf>();
  /** The rows taken by shelves */
  private bottom = 0;
  private readonly maxHeight: number;

  /** Whether a glyph was given a placeholder for want of a place (warned about once) */
  isFull = false;

  private _count = 0;
  /** The number of cells */
  get count() {
    return this._count;
  }

  constructor({ width, height, maxHeight } = GlyphPageSize) {
    this.maxHeight = maxHeight;
    this.texture = { array: new Uint8Array(width * height), width, height, version: 0, kept: true };
  }

  /** Whether a cell of `w` by `h` texels has a place, the page grown for it if need be */
  fits(w: number, h: number) {
    const { width } = this.texture;
    if (w > width) return false;
    const shelf = this.shelves.get(h);
    return (!!shelf && shelf.x + w <= width) || this.bottom + h <= this.maxHeight;
  }

  /** Writes a cell (`w` by `h` bytes, row by row) and gives its left top texel; undefined when the page is full */
  add(data: Uint8Array, w: number, h: number): { x: number; y: number } | undefined {
    if (!this.fits(w, h)) return;
    const { width } = this.texture;
    let shelf = this.shelves.get(h);
    if (!shelf || shelf.x + w > width) {
      shelf = { x: 0, y: this.bottom };
      this.shelves.set(h, shelf);
      this.bottom += h;
      this.grow(this.bottom);
    }
    const { x, y } = shelf;
    const { array } = this.texture;
    for (let row = 0; row < h; ++row) {
      array.set(data.subarray(row * w, (row + 1) * w), (y + row) * width + x);
    }
    shelf.x += w;
    this._count += 1;
    // written in place: the shared textures of the page upload these rows
    TextureChanges.writeRows(this.texture, y, y + h);
    return { x, y };
  }

  /** The page has no place left and another takes over: contexts free its texture with its last text */
  retire() {
    this.texture.kept = false;
  }

  private grow(rows: number) {
    const image = this.texture as { array: Uint8Array; height: number; readonly width: number; version: number };
    if (rows <= image.height) return;
    let { height } = image;
    while (height < rows) height = Math.min(height * 2, this.maxHeight);
    const array = new Uint8Array(image.width * height);
    array.set(image.array);
    image.array = array;
    image.height = height;
    // a version without rows: all of it is uploaded, into storage of the new size
    image.version += 1;
  }
}
