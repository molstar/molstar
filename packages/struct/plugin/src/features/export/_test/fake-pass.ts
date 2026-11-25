/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ImageTiles } from '@molstar/graphics/canvas3d/passes/image-tiles';
import type { ImagePixelsOptions } from '@molstar/graphics/canvas3d/passes/image';
import type { standInCanvasHost } from '../../canvas/_test/stand-in.js';

/** A frame pixel's color: a function of its position, so a region or a stitched frame is checkable. */
export const pixelAt = (x: number, y: number) => [(x * 7) & 255, (y * 13) & 255, (x ^ y) & 255, 255] as const;

/**
 * The engine's image pass as the export path drives it, with no GPU: the tile grid is the engine's own
 * (`ImageTiles`), each tile reported before it "renders"; pixels by `pixelAt`, a disc of "content" in the middle.
 */
export function fakeImagePass(
  options: { maxRenderbufferSize?: number; untileable?: string[]; hold?: Promise<void> } = {},
) {
  const calls: { width: number; height: number; options?: ImagePixelsOptions; tiles: number }[] = [];
  const props: Record<string, unknown>[] = [];
  const pass = {
    setProps: (p: Record<string, unknown>) => props.push(p),
    untileableEffects: () => options.untileable ?? [],
    updateBackground: async () => {},
    async getPixels(_runtime: unknown, width: number, height: number, o?: ImagePixelsOptions) {
      if (options.hold) await options.hold;
      const region = o?.region ?? { x: 0, y: 0, width, height };
      const grid = ImageTiles.grid(width, height, o?.maxTargetSize ?? Number.POSITIVE_INFINITY, o?.overlap ?? 0);
      const tiles = grid.tiles.filter((t) => ImageTiles.intersect(t.inner, region));
      for (let i = 0; i < tiles.length; ++i) await o?.onTile?.(i, tiles.length);
      calls.push({ width, height, ...(o ? { options: o } : {}), tiles: tiles.length });
      const data = new Uint8Array(region.width * region.height * 4);
      const bg = ((props.at(-1)?.renderer as { backgroundColor?: number } | undefined)?.backgroundColor ?? 0) as number;
      const cx = width / 2;
      const cy = height / 2;
      const r = Math.min(width, height) / 4;
      for (let j = 0; j < region.height; ++j)
        for (let i = 0; i < region.width; ++i) {
          const x = region.x + i;
          const y = region.y + j;
          const inside = (x - cx) ** 2 + (y - cy) ** 2 < r * r;
          // the background the props give; the content its position's color
          const c = inside ? pixelAt(x, y) : [(bg >> 16) & 255, (bg >> 8) & 255, bg & 255, 255];
          data.set(c, (j * region.width + i) * 4);
        }
      return { data, width: region.width, height: region.height, grid };
    },
  };
  return { pass, calls, props };
}

/** The stand-in canvas given the fake image pass and the device's limits. */
export function withImagePass(
  standIn: ReturnType<typeof standInCanvasHost>,
  fake: ReturnType<typeof fakeImagePass>,
  maxTarget = 8192,
) {
  Object.assign(standIn.canvas3d, {
    getImagePass: () => fake.pass,
    graphics: { resources: { limits: { maxRenderbufferSize: maxTarget, maxTextureSize: maxTarget } } },
  });
  return standIn;
}
