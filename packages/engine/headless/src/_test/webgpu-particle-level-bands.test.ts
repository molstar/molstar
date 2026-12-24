/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { mkdirSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { now } from '@molstar/core/util/now';
import { type GraphicsRenderObject, isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import { ParticlesRepresentation3D } from '@molstar/engine/state/transforms/particles/representation';
import { ParticleTileSetFromList, ParticleTilesView } from '@molstar/engine/state/transforms/particles/tiles';
import { WebGPU } from './webgpu-module.js';
import { png } from './png.js';
import { Size, Tolerance, ByInstanceMs, RetellMs, createScene, shortenWaits } from './particle-target-scene.js';

shortenWaits();

/**
 * The level of each pixel of `data` (RGBA) by the levels' debug tint (`RendererProps.debugLevels`: its hue from red for
 * level 0 to blue for level 5), -1 where none reads (the background, an edge's shading)
 */
function getTintLevels(data: ArrayLike<number>) {
  const levels = new Int8Array(data.length / 4).fill(-1);
  for (let k = 0; k < data.length; k += 4) {
    const [r, g, b] = [data[k] / 255, data[k + 1] / 255, data[k + 2] / 255];
    const hi = Math.max(r, g, b);
    const d = hi - Math.min(r, g, b);
    if (hi < 0.15 || d < 0.5 * hi) continue;
    let h = hi === r ? ((g - b) / d) % 6 : hi === g ? (b - r) / d + 2 : (r - g) / d + 4;
    h = (h < 0 ? h + 6 : h) / 6;
    if (h > 0.75) continue;
    levels[k / 4] = Math.min(5, Math.round((h / (2 / 3)) * 5));
  }
  return levels;
}

/**
 * The 2 by 2 blocks of pixels of `levels` (`Size` square) showing two neighbouring levels at once: a band's dither
 * (its pixels split between the copy's two levels) or an edge between copies of either
 */
function countMixedBlocks(levels: Int8Array) {
  let n = 0;
  for (let y = 0; y < Size - 1; y += 2) {
    for (let x = 0; x < Size - 1; x += 2) {
      const o = y * Size + x;
      const seen = [levels[o], levels[o + 1], levels[o + Size], levels[o + Size + 1]].filter((l) => l >= 0);
      const lo = Math.min(...seen);
      const hi = Math.max(...seen);
      if (seen.length === 4 && hi === lo + 1) n++;
    }
  }
  return n;
}

/**
 * The pixels of `image` (RGBA, `Size` square) drawn (not the white background's), and its holes: background pixels
 * with drawn ones on all four sides (where a band's two levels' dithers would leave a pixel to neither)
 */
function getCoverage(image: number[]) {
  const drawn = (x: number, y: number) => {
    const k = (y * Size + x) * 4;
    return image[k] !== 255 || image[k + 1] !== 255 || image[k + 2] !== 255;
  };
  let filled = 0;
  let holes = 0;
  for (let y = 0; y < Size; ++y) {
    for (let x = 0; x < Size; ++x) {
      if (drawn(x, y)) filled++;
      else if (x > 0 && y > 0 && x < Size - 1 && y < Size - 1) {
        if (drawn(x - 1, y) && drawn(x + 1, y) && drawn(x, y - 1) && drawn(x, y + 1)) holes++;
      }
    }
  }
  return { filled, holes };
}

// The images: `MOLSTAR_BAND_OUT=<folder> pnpm test:native -- webgpu <this file> -t band`
const BandOut = process.env.MOLSTAR_BAND_OUT;

describe.skipIf(!WebGPU.module)("a band between a page store copy's levels on WebGPU", () => {
  it(
    "splits a band copy's pixels between its two levels by the dither, none of them dropped",
    { tags: ['medium'] },
    async () => {
      const { plugin, errors, withTargets } = await createScene();
      try {
        const canvas = plugin.canvas3d!;
        canvas.setProps({
          multiSample: { ...canvas.props.multiSample, mode: 'off' },
          renderer: { ...canvas.props.renderer, debugLevels: true },
        });
        const passes = plugin.renderer.canvas3dContext!.passes;
        let time = now();
        const frame = async () => {
          canvas.commit(true);
          canvas.requestDraw();
          canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
          return Array.from(await canvas.graphics.readRenderTarget(passes.draw.drawTarget, 0, 0, Size, Size));
        };
        // the copies in a page store: a slot view of their tiles (every tile)
        const tiles = await plugin.build().to(withTargets).apply(ParticleTileSetFromList, { cells: 2 }).commit();
        const slots = await plugin
          .build()
          .to(tiles.ref)
          .apply(ParticleTilesView, { tiles: { name: 'ids', params: { ids: '0-7' } }, frame: 0, slots: true })
          .commit();
        /**
         * the copies as Gaussian surfaces made on the GPU with levels, their band `lodFade` taken by `lodFadeBy`: the
         * images at `views`
         */
        const draw = async (lodFade: number, views: number[], lodFadeBy = 'instance') => {
          const structure = {
            type: 'gaussian-surface',
            quality: 'custom',
            resolution: 1,
            lodTolerance: Tolerance,
            tryUseGpu: true,
            lodFade,
            // the copies a few pixels across: their octahedra from a pixel on, their grids' band before
            lodFarPixels: 1,
          };
          const repr = await plugin
            .build()
            .to(slots)
            .apply(ParticlesRepresentation3D, {
              type: { name: 'target', params: { lodFadeBy, structure } },
              sizeTheme: { name: 'particle-size', params: { scale: 1, defaultSize: 50 } },
            } as never)
            .commit();
          for (let k = 0; k < 4; ++k) await frame();
          const { center, radius } = canvas.boundingSphere;
          const objects = repr.cell!.obj!.data.repr.renderObjects as GraphicsRenderObject[];
          const paged = objects.filter(
            (o) =>
              isMergedRenderObject(o) && !!(o as { merged?: { source?: { paged?: unknown } } }).merged?.source?.paged,
          ).length;
          const images: number[][] = [];
          for (const d of views) {
            // from the side and above: the copies over a range of distances, across their levels' boundaries
            canvas.camera.setState({
              target: Vec3.clone(center),
              position: Vec3.add(Vec3(), center, Vec3.create(0, -radius * d, radius * d * 0.6)),
              up: Vec3.create(0, 0, 1),
            });
            // the finer levels its copies want made (told once a while, `MergedWantsTimes`), then drawn alike twice
            let last: number[] = [];
            for (let k = 0; k < 20; ++k) {
              await frame();
              await new Promise((r) => setTimeout(r, ByInstanceMs + RetellMs + 50));
              const next = await frame();
              if (k > 2 && next.every((v, i) => v === last[i])) break;
              last = next;
            }
            images.push(last);
          }
          await plugin.build().delete(repr.ref).commit();
          return { images, paged };
        };
        const views = [0.5, 1];
        const sharp = await draw(0, views);
        const band = await draw(0.3, views);
        // the band by each fragment's distance (`levelBandAt`): the change sweeping through a copy
        const byFragment = await draw(0.3, views, 'fragment');
        // a page store's surfaces (the cull writes the band), not objects of their own
        expect(band.paged).toBeGreaterThan(0);
        expect(byFragment.paged).toBeGreaterThan(0);
        const sums = { mixed: [0, 0, 0], filled: [0, 0, 0], holes: [0, 0, 0] };
        for (let v = 0; v < views.length; ++v) {
          for (const [k, image] of [sharp.images[v], band.images[v], byFragment.images[v]].entries()) {
            sums.mixed[k] += countMixedBlocks(getTintLevels(image));
            const { filled, holes } = getCoverage(image);
            sums.filled[k] += filled;
            sums.holes[k] += holes;
          }
          if (BandOut) {
            mkdirSync(BandOut, { recursive: true });
            writeFileSync(join(BandOut, `band-0-view${v}.png`), png(new Uint8Array(sharp.images[v]), Size, Size));
            writeFileSync(join(BandOut, `band-0.3-view${v}.png`), png(new Uint8Array(band.images[v]), Size, Size));
            writeFileSync(
              join(BandOut, `band-0.3-fragment-view${v}.png`),
              png(new Uint8Array(byFragment.images[v]), Size, Size),
            );
          }
        }
        // the band's dither: many more blocks of two levels' pixels than the edges between copies alone (8 to 70 here)
        expect(sums.mixed[1]).toBeGreaterThan(2 * sums.mixed[0] + 20);
        // its pixels split, none dropped: no more holes than without (3 and 8 of 4,500 pixels here), about as much
        // drawn (a band's copy partly at its coarser level's surface, a bit smaller: 3 % less here)
        expect(sums.holes[1]).toBeLessThanOrEqual(sums.holes[0] + 5);
        expect(Math.abs(sums.filled[1] / sums.filled[0] - 1)).toBeLessThan(0.1);
        // by each fragment's distance alike: a dither of two levels, none dropped
        expect(sums.mixed[2]).toBeGreaterThan(2 * sums.mixed[0] + 20);
        expect(sums.holes[2]).toBeLessThanOrEqual(sums.holes[0] + 5);
        expect(Math.abs(sums.filled[2] / sums.filled[0] - 1)).toBeLessThan(0.1);
        console.log('band mixed, holes, filled', JSON.stringify(sums));
        expect(errors).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
    180_000,
  );

  it(
    "takes a large copy's band by its fragments: its near part at one level while its far part is at the other",
    { tags: ['medium'] },
    async () => {
      const { plugin, errors, withTargets } = await createScene(1);
      try {
        const canvas = plugin.canvas3d!;
        canvas.setProps({
          multiSample: { ...canvas.props.multiSample, mode: 'off' },
          renderer: { ...canvas.props.renderer, debugLevels: true },
        });
        const passes = plugin.renderer.canvas3dContext!.passes;
        let time = now();
        const frame = async () => {
          canvas.commit(true);
          canvas.requestDraw();
          canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
          return Array.from(await canvas.graphics.readRenderTarget(passes.draw.drawTarget, 0, 0, Size, Size));
        };
        const tiles = await plugin.build().to(withTargets).apply(ParticleTileSetFromList, { cells: 2 }).commit();
        const slots = await plugin
          .build()
          .to(tiles.ref)
          .apply(ParticleTilesView, { tiles: { name: 'ids', params: { ids: '0-7' } }, frame: 0, slots: true })
          .commit();
        /**
         * the copy as a Gaussian surface with levels nearer than the other tests' (a tolerance of 4: the copy large on
         * screen at a boundary) and a wide band taken by `lodFadeBy`: its images at `views`
         */
        const draw = async (views: number[], lodFadeBy: string) => {
          const structure = {
            type: 'gaussian-surface',
            quality: 'custom',
            resolution: 1,
            lodTolerance: 4,
            tryUseGpu: true,
            lodFade: 0.9,
          };
          const repr = await plugin
            .build()
            .to(slots)
            .apply(ParticlesRepresentation3D, {
              type: { name: 'target', params: { lodFadeBy, structure } },
              sizeTheme: { name: 'particle-size', params: { scale: 1, defaultSize: 50 } },
            } as never)
            .commit();
          for (let k = 0; k < 4; ++k) await frame();
          const { center, radius } = canvas.boundingSphere;
          const images: number[][] = [];
          for (const d of views) {
            // from the side and above: the copy's rows over its depth
            canvas.camera.setState({
              target: Vec3.clone(center),
              position: Vec3.add(Vec3(), center, Vec3.create(0, -radius * d, radius * d * 0.6)),
              up: Vec3.create(0, 0, 1),
            });
            let last: number[] = [];
            for (let k = 0; k < 20; ++k) {
              await frame();
              await new Promise((r) => setTimeout(r, ByInstanceMs + RetellMs + 50));
              const next = await frame();
              if (k > 2 && next.every((v, i) => v === last[i])) break;
              last = next;
            }
            images.push(last);
          }
          await plugin.build().delete(repr.ref).commit();
          return images;
        };
        const views = [0.75, 1, 1.25, 1.5, 2, 2.5, 3];
        const byInstance = await draw(views, 'instance');
        const byFragment = await draw(views, 'fragment');
        const split = (image: number[]) => getRowSplit(getTintLevels(image));
        const instanceSplits = byInstance.map(split);
        const fragmentSplits = byFragment.map(split);
        const holes = [byInstance, byFragment].map((images) => images.reduce((n, i) => n + getCoverage(i).holes, 0));
        const gap = (r: { top: number; bottom: number }) => Math.abs(r.top - r.bottom);
        // by the copy one share over all of it: its near and far rows split alike (within 0.04 here)
        for (const r of instanceSplits) expect(gap(r)).toBeLessThan(0.08);
        // by each fragment's distance the change sweeps through it: its far rows more at the coarser level (0.16 to
        // 0.27 apart where the copy is in the band here)
        expect(fragmentSplits.filter((r) => gap(r) > 0.12).length).toBeGreaterThanOrEqual(2);
        // none dropped by both sides: a few pixels where the coarser surface's fragments are a little deeper (8 of
        // 26,000 here)
        expect(holes[1]).toBeLessThanOrEqual(holes[0] + 20);
        console.log('large copy splits, holes', JSON.stringify({ instanceSplits, fragmentSplits, holes }));
        if (BandOut) {
          mkdirSync(BandOut, { recursive: true });
          views.forEach((_, v) => {
            writeFileSync(join(BandOut, `large-instance-view${v}.png`), png(new Uint8Array(byInstance[v]), Size, Size));
            writeFileSync(join(BandOut, `large-fragment-view${v}.png`), png(new Uint8Array(byFragment[v]), Size, Size));
          });
        }
        expect(errors).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
    180_000,
  );
});

/**
 * Of the pixels of `levels` (`Size` square) at the lowest level drawn and the one above it: the coarser's share in
 * the image's top half of those rows and in its bottom half, and how many pixels
 */
function getRowSplit(levels: Int8Array) {
  let lo = 6;
  for (const l of levels) if (l >= 0 && l < lo) lo = l;
  let first = Size;
  let last = -1;
  for (let k = 0; k < levels.length; ++k) {
    if (levels[k] !== lo && levels[k] !== lo + 1) continue;
    const y = Math.floor(k / Size);
    first = Math.min(first, y);
    last = Math.max(last, y);
  }
  const mid = (first + last) / 2;
  const n = [0, 0];
  const coarse = [0, 0];
  for (let k = 0; k < levels.length; ++k) {
    if (levels[k] !== lo && levels[k] !== lo + 1) continue;
    const h = Math.floor(k / Size) < mid ? 0 : 1;
    n[h]++;
    if (levels[k] === lo + 1) coarse[h]++;
  }
  return {
    lo,
    top: n[0] ? +(coarse[0] / n[0]).toFixed(2) : 0,
    bottom: n[1] ? +(coarse[1] / n[1]).toFixed(2) : 0,
    n: n[0] + n[1],
  };
}
