/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Camera } from '../../camera.js';
import { cameraProject, Viewport } from '../../camera/util.js';
import { ImageParams, ImagePass } from '../image.js';
import { type ImageRect, ImageTiles } from '../image-tiles.js';
import { DefaultCanvasEffects } from '../../effects/default.js';
import { SsaoParams } from '../params.js';

const ssaoOn = PD.getDefaultValues(SsaoParams);

describe('the tile grid', () => {
  it('is one tile, no overlap, when the frame fits the render target', () => {
    const g = ImageTiles.grid(4096, 2000, 4096, 64);
    expect(g).toMatchObject({ columns: 1, rows: 1, overlap: 0 });
    expect(g.tiles[0].outer).toEqual({ x: 0, y: 0, width: 4096, height: 2000 });
  });

  it('covers 8,192² on targets of 4,096 once, each rendered part within the target', () => {
    const g = ImageTiles.grid(8192, 8192, 4096, 64);
    expect([g.columns, g.rows]).toEqual([3, 3]);
    for (const t of g.tiles) {
      expect(t.outer.width).toBeLessThanOrEqual(4096);
      expect(t.outer.height).toBeLessThanOrEqual(4096);
      // the overlap reaches past the inner part on each side inside the frame
      expect(t.inner.x - t.outer.x).toBe(t.inner.x === 0 ? 0 : 64);
      expect(t.inner.y - t.outer.y).toBe(t.inner.y === 0 ? 0 : 64);
    }
    // every pixel of the frame (sampled, and each tile's corners) is in exactly one tile's inner part
    const xs = new Set<number>([0, 8191]);
    for (const t of g.tiles) for (const v of [t.inner.x - 1, t.inner.x, t.inner.x + t.inner.width - 1]) xs.add(v);
    for (let v = 0; v < 8192; v += 89) xs.add(v);
    const samples = [...xs].filter((v) => v >= 0 && v < 8192);
    const inside = (r: ImageRect, x: number, y: number) =>
      x >= r.x && x < r.x + r.width && y >= r.y && y < r.y + r.height;
    let twice = 0;
    let none = 0;
    for (const y of samples)
      for (const x of samples) {
        const n = g.tiles.filter((t) => inside(t.inner, x, y)).length;
        if (n > 1) twice++;
        if (n === 0) none++;
      }
    expect([twice, none]).toEqual([0, 0]);
  });

  it('keeps the frame grids of reduced passes: rendered parts at multiples of the alignment inside the frame', () => {
    const [width, height] = [1000, 900];
    for (const fromBottom of [false, true]) {
      const g = ImageTiles.grid(width, height, 256, 20, 32, fromBottom);
      expect(g.align).toBe(32);
      expect(g.tiles.length).toBeGreaterThan(9);
      for (const t of g.tiles) {
        const o = t.outer;
        expect(o.width).toBeLessThanOrEqual(256);
        expect(o.height).toBeLessThanOrEqual(256);
        // each edge at the frame's or on the grid: from the top-left (WebGPU's texels) or the bottom-left (WebGL's)
        const top = fromBottom ? height - o.y : o.y;
        const bottom = fromBottom ? height - o.y - o.height : o.y + o.height;
        for (const e of [o.x, top, bottom]) expect(e % 32 === 0 || e === height).toBe(true);
        expect((o.x + o.width) % 32 === 0 || o.x + o.width === width).toBe(true);
        // the overlap at least the one asked for, inside the frame
        expect(t.inner.x - o.x).toBeGreaterThanOrEqual(Math.min(t.inner.x, 20));
        expect(t.inner.y - o.y).toBeGreaterThanOrEqual(Math.min(t.inner.y, 20));
        const right = t.inner.x + t.inner.width;
        expect(o.x + o.width - right).toBeGreaterThanOrEqual(Math.min(width - right, 20));
        const below = t.inner.y + t.inner.height;
        expect(o.y + o.height - below).toBeGreaterThanOrEqual(Math.min(height - below, 20));
      }
      const inner = g.tiles.reduce((n, t) => n + t.inner.width * t.inner.height, 0);
      expect(inner).toBe(width * height);
      // in reading order
      expect(g.tiles[0].inner).toMatchObject({ x: 0, y: 0 });
    }
  });

  it('halves the alignment where tiles of the target side cannot keep it; one tile is aligned', () => {
    expect(ImageTiles.grid(400, 400, 128, 16, 64).align).toBe(32);
    expect(ImageTiles.grid(100, 100, 128, 16, 64).align).toBe(1);
  });

  it("renders a guard band past the frame's edges: the edge tiles' outer rects reach past it, aligned", () => {
    // one tile where the frame fits with its band, the band rounded up to the alignment
    const one = ImageTiles.grid(100, 80, 140, 16, 8, false, 10);
    expect([one.tiles.length, one.band, one.align]).toEqual([1, 16, 8]);
    expect(one.tiles[0].outer).toEqual({ x: -16, y: -16, width: 132, height: 112 });
    expect(one.tiles[0].inner).toEqual({ x: 0, y: 0, width: 100, height: 80 });
    // past it, tiles: the band on the frame's edges, the overlap inside, each within the target
    for (const fromBottom of [false, true]) {
      const g = ImageTiles.grid(400, 300, 128, 16, 8, fromBottom, 20);
      expect(g.band).toBe(24);
      const xs = g.tiles.map((t) => t.outer.x);
      const ys = g.tiles.map((t) => t.outer.y);
      expect(Math.min(...xs)).toBe(-24);
      expect(Math.min(...ys)).toBe(-24);
      expect(Math.max(...g.tiles.map((t) => t.outer.x + t.outer.width))).toBe(424);
      expect(Math.max(...g.tiles.map((t) => t.outer.y + t.outer.height))).toBe(324);
      for (const t of g.tiles) {
        expect(Math.max(t.outer.width, t.outer.height)).toBeLessThanOrEqual(128);
        expect(Math.abs(t.outer.x % 8)).toBe(0);
        // the inner parts are the frame's
        expect(t.inner.x).toBeGreaterThanOrEqual(0);
        expect(t.inner.y).toBeGreaterThanOrEqual(0);
      }
      expect(g.tiles.reduce((n, t) => n + t.inner.width * t.inner.height, 0)).toBe(400 * 300);
    }
    // past a quarter of the target, cut to whole periods of the largest grid within it (bloom's 128 on targets of 128)
    expect(ImageTiles.grid(256, 256, 128, 16, 128, false, 40).band).toBe(32);
    // no band: as before
    expect(ImageTiles.grid(100, 80, 128, 16, 8, false, 0).tiles[0].outer).toEqual({
      x: 0,
      y: 0,
      width: 100,
      height: 80,
    });
  });

  it("the guard band's width: off, the effects' reach, or a share of the longer side, at most an eighth", () => {
    const band = (guardBand: unknown, reach = 40) =>
      ImagePass.guardBand({ guardBand } as Parameters<typeof ImagePass.guardBand>[0], 800, 400, reach);
    expect(band({ name: 'off', params: {} })).toBe(0);
    expect(band({ name: 'auto', params: {} })).toBe(40);
    expect(band({ name: 'auto', params: {} }, 500)).toBe(100);
    expect(band({ name: 'on', params: { size: 0.05 } })).toBe(40);
    expect(band({ name: 'on', params: { size: 0.125 } })).toBe(100);
  });

  it("the guard band's period: the grids', with `auto` bloom's no coarser than the band rounded up to a power of two", () => {
    const props = PD.getDefaultValues(ImageParams);
    const bloom = (guardBand: unknown) => ({
      ...props,
      guardBand: guardBand as typeof props.guardBand,
      postprocessing: {
        ...props.postprocessing,
        enabled: true,
        bloom: { name: 'on' as const, params: { ...props.postprocessing.bloom.params, mode: 'luminosity' as const } },
      },
    });
    const auto = bloom({ name: 'auto', params: {} });
    const align = ImagePass.tileAlign(auto, 1);
    expect(align).toBe(128);
    // 60 at 480²: 64, not 128 (the whole period: up to twice the band)
    expect(ImagePass.guardAlign(auto, 1, 60)).toBe(64);
    expect(ImageTiles.grid(480, 480, 512, 64, align, false, 60, ImagePass.guardAlign(auto, 1, 60)).band).toBe(64);
    expect(ImagePass.guardAlign(auto, 1, 64)).toBe(64);
    expect(ImagePass.guardAlign(auto, 1, 300)).toBe(128);
    // a size asked for (`on`): the whole period
    expect(ImagePass.guardAlign(bloom({ name: 'on', params: { size: 0.05 } }), 1, 60)).toBe(128);
    // the other grids' periods kept: occlusion's texel, 8 at an eighth (bloom's 4 for a band of 3)
    const occlusion = {
      ...auto,
      postprocessing: {
        ...auto.postprocessing,
        occlusion: { name: 'on' as const, params: { ...ssaoOn, resolutionScale: 0.125 } },
      },
    };
    expect(ImagePass.guardAlign(occlusion, 1, 3)).toBe(8);
  });

  it('rounds reduced scales down to powers of two', () => {
    expect([1, 2, 0.75, 0.5, 0.3, 0.25, 0.1].map(ImageTiles.reducedScale)).toEqual([
      1, 1, 0.5, 0.5, 0.25, 0.25, 0.0625,
    ]);
  });

  it('refuses an overlap that leaves no tile, and an empty frame', () => {
    expect(() => ImageTiles.grid(100, 100, 64, 32)).toThrow(/no tile/);
    expect(() => ImageTiles.grid(0, 100, 64, 8)).toThrow(/frame/);
  });
});

/** A "render" of a frame region: each pixel a function of its frame position, wrong within `kernel` of a cut edge */
function renderRegion(frame: ImageRect, outer: ImageRect, kernel: number) {
  const out = new Uint8Array(outer.width * outer.height * 4);
  for (let j = 0; j < outer.height; ++j)
    for (let i = 0; i < outer.width; ++i) {
      const x = outer.x + i;
      const y = outer.y + j;
      // a screen-space effect sees only its own target: near an edge that is not the frame's it goes wrong
      const cutLeft = outer.x > frame.x && i < kernel;
      const cutTop = outer.y > frame.y && j < kernel;
      const cutRight = outer.x + outer.width < frame.width && outer.width - i <= kernel;
      const cutBottom = outer.y + outer.height < frame.height && outer.height - j <= kernel;
      const wrong = cutLeft || cutTop || cutRight || cutBottom;
      const o = (j * outer.width + i) * 4;
      out[o] = wrong ? 255 : (x * 7) & 255;
      out[o + 1] = wrong ? 0 : (y * 13) & 255;
      out[o + 2] = (x ^ y) & 255;
      out[o + 3] = 255;
    }
  return out;
}

function stitch(width: number, height: number, maxSide: number, overlap: number, kernel: number, region?: ImageRect) {
  const frame = { x: 0, y: 0, width, height };
  const r = region ?? frame;
  const out = new Uint8Array(r.width * r.height * 4);
  const g = ImageTiles.grid(width, height, maxSide, overlap);
  for (const t of g.tiles) {
    const part = ImageTiles.intersect(t.inner, r);
    if (part) ImageTiles.blit(out, r, renderRegion(frame, t.outer, kernel), t.outer, part);
  }
  return out;
}

describe('stitching tiles', () => {
  it('equals the untiled frame when the overlap covers the effect kernel', () => {
    const whole = renderRegion({ x: 0, y: 0, width: 300, height: 170 }, { x: 0, y: 0, width: 300, height: 170 }, 6);
    expect(stitch(300, 170, 64, 8, 6)).toEqual(whole);
  });

  it('seams when the overlap is narrower than the kernel (why each effect sets its own)', () => {
    const whole = renderRegion({ x: 0, y: 0, width: 300, height: 170 }, { x: 0, y: 0, width: 300, height: 170 }, 6);
    expect(stitch(300, 170, 64, 2, 6)).not.toEqual(whole);
  });

  it('reads a region of the frame (a crop) from the tiles it meets', () => {
    const region = { x: 37, y: 21, width: 150, height: 90 };
    const frame = { x: 0, y: 0, width: 300, height: 170 };
    const whole = renderRegion(frame, region, 0);
    expect(stitch(300, 170, 64, 8, 6, region)).toEqual(whole);
  });
});

/** Window coordinates (top-left origin) of `p` in `camera` */
function project(camera: Camera, p: Vec3) {
  const c = cameraProject(Vec4(), p, camera.viewport, camera.projectionView);
  return [c[0], c[1]];
}

describe("a tile's camera: a sub-frustum of the frame's (`Camera.Crop`)", () => {
  for (const mode of ['perspective', 'orthographic'] as const) {
    it(`draws a point where the frame does, less the tile's offset (${mode})`, () => {
      const state = { mode, position: Vec3.create(30, 40, 100), radius: 20, radiusMax: 20 };
      const frame = new Camera(state, Viewport.create(0, 0, 1000, 600));
      frame.update();
      const tile = new Camera(state, Viewport.create(0, 0, 300, 200));
      Camera.setCrop(tile.crop, 1000, 600, 640, 380);
      tile.update();
      for (const p of [Vec3.create(0, 0, 0), Vec3.create(12, -5, 3), Vec3.create(-8, 9, -11)]) {
        const [fx, fy] = project(frame, p);
        const [tx, ty] = project(tile, p);
        expect(tx).toBeCloseTo(fx - 640, 3);
        expect(ty).toBeCloseTo(fy - 380, 3);
      }
    });
  }
});

describe('what tiles', () => {
  it("every pass tiles, overlapping by its reach: the scene passes' largest and the chain added", () => {
    const props = PD.getDefaultValues(ImageParams);
    const on = {
      ...props,
      postprocessing: {
        ...props.postprocessing,
        enabled: true,
        bloom: { name: 'on', params: { ...props.postprocessing.bloom.params, mode: 'luminosity' } },
        dof: { name: 'on', params: { blurReach: 0.004 } },
        occlusion: { name: 'on', params: { ...ssaoOn, distance: 32, blurReach: 0.04, resolutionScale: 0.5 } },
        shadow: { name: 'on', params: { maxDistance: 3 } },
        outline: { name: 'on', params: { width: 0.005 } },
        antialiasing: { name: 'fxaa', params: { iterations: 12 } },
        sharpening: { name: 'on', params: {} },
      },
    } as unknown as typeof props;
    const view = { ppu: 10, pixelRatio: 1, frameWidth: 1000, frameHeight: 1000 };
    const { reaches, overlap } = ImagePass.tileReach(on, DefaultCanvasEffects, view);
    expect(reaches).toEqual({
      // 2^5 Å at 10 px an Å and a far sample's level cell (1/32 of it), the blur's 20 texels and the upsampling's 1
      // at half resolution
      occlusion: 330 + 42,
      // its march, 3 Å, and its filtered read
      shadow: 31,
      outline: 3,
      // 5 levels (0.035 of 1000 px: 2^5.13) at a spread of 0.85: (0.85 + 3) * 2^6
      bloom: 247,
      // 4 texels a side, filtered
      dof: 5,
      // 26.5 px along an edge, and the blend
      antialiasing: 28,
      sharpening: 1,
    });
    // the scene's passes side by side (occlusion the largest), then the chain's effects one after another
    expect(overlap).toBe(372 + 5 + 28 + 1);
    expect(ImagePass.tileOverlap(on, DefaultCanvasEffects, view)).toBe(overlap);
    // no camera: the reaches in world units count nothing, those in pixels do
    expect(ImagePass.tileReach(on, DefaultCanvasEffects, { ...view, ppu: 0 }).reaches.occlusion).toBe(42);
    // the pixel ratio: the outline's width and occlusion's blur in heights of the frame unchanged (its resolution at
    // most the CSS pixels', half already)
    const hiDpi = ImagePass.tileReach(on, DefaultCanvasEffects, { ...view, ppu: 0, pixelRatio: 2 }).reaches;
    expect([hiDpi.outline, hiDpi.occlusion]).toEqual([3, 42]);
    // multi-scale: the largest level (3 frame heights, and its level cell: 3094) past any overlap, but finite
    const multiScale = {
      ...on,
      postprocessing: {
        ...on.postprocessing,
        occlusion: {
          name: 'on',
          params: { ...on.postprocessing.occlusion.params, multiScale: { name: 'on', params: { reach: 3 } } },
        },
      },
    } as unknown as typeof props;
    expect(ImagePass.tileReach(multiScale, DefaultCanvasEffects, view).reaches.occlusion).toBe(3094 + 42);
    // off: nothing reaches but the passes before the chain (the volumes' upsampling at half resolution, marking's edges)
    const off = { ...on, postprocessing: { ...on.postprocessing, enabled: false } };
    expect(ImagePass.tileReach(off, DefaultCanvasEffects, view)).toEqual({
      reaches: {},
      overlap: 2,
      context: [],
      chain: 0,
      guard: 0,
    });
    // past a budget, occlusion's far samples read the frame's context: its near samples (the full depth, 32 SSAO texels
    // at half resolution), blur and upsampling stay in the tile; bloom's levels within what the chain leaves of it
    // (100 − 34: three, 62 px) in the tile, the coarser the frame's; the chain counts its reach
    const budgeted = ImagePass.tileReach(on, DefaultCanvasEffects, view, undefined, 100);
    expect(budgeted.context).toEqual(['occlusion', 'bloom']);
    expect([budgeted.reaches.occlusion, budgeted.reaches.bloom, budgeted.chain]).toEqual([64 + 42, 62, 5 + 28 + 1]);
    expect(budgeted.overlap).toBe(64 + 42 + 5 + 28 + 1);
    // bloom's coarser levels are gathered from the tiles (a render of each): past its own budget only (300 − 34), here
    // within it; past it (200 − 34), its levels within the budget in the tile, as above
    const within = ImagePass.tileReach(on, DefaultCanvasEffects, view, undefined, 100, 300);
    expect(within.context).toEqual(['occlusion']);
    expect([within.reaches.occlusion, within.reaches.bloom]).toEqual([64 + 42, 247]);
    const past = ImagePass.tileReach(on, DefaultCanvasEffects, view, undefined, 100, 200);
    expect(past.context).toEqual(['occlusion', 'bloom']);
    expect(past.reaches.bloom).toBe(62);
    // past the frame's edge, occlusion's samples (2^5 Å at 10 px an Å, its largest) and the shadows' rays read the
    // context's guard band
    expect(budgeted.guard).toBe(320);
    // illumination, a scene pass: its paths (16 Å at 10 px an Å a bounce, a texel's read) and its denoise (±15); past
    // the budget the paths read the context, the denoise stays in the tile; past the frame, they read its guard band
    const lit = { ...on, illumination: { ...on.illumination, enabled: true, rayDistance: 16, bounces: 1 } };
    const traced = ImagePass.tileReach(lit, DefaultCanvasEffects, view);
    expect([traced.reaches.illumination, traced.context, traced.guard]).toEqual([161 + 15, [], 320]);
    // a bounce starts where the last hit
    const bounced = { ...lit, illumination: { ...lit.illumination, bounces: 2 } };
    expect(ImagePass.tileReach(bounced, DefaultCanvasEffects, view).reaches.illumination).toBe(321 + 15);
    expect(traced.overlap).toBe(372 + 5 + 28 + 1);
    const far = { ...lit, illumination: { ...lit.illumination, rayDistance: 64 } };
    const unbudgeted = ImagePass.tileReach(far, DefaultCanvasEffects, view);
    expect([unbudgeted.reaches.illumination, unbudgeted.overlap, unbudgeted.guard]).toEqual([656, 656 + 34, 641]);
    const tiled = ImagePass.tileReach(far, DefaultCanvasEffects, view, undefined, 100);
    expect([tiled.reaches.illumination, tiled.context, tiled.overlap]).toEqual([
      16,
      ['occlusion', 'bloom', 'illumination'],
      140,
    ]);
  });

  it("a tiled frame's context: the largest power-of-two fraction, at most a half, fitting the target", () => {
    expect(ImageTiles.contextScale(240, 240, 128)).toBe(0.5);
    expect(ImageTiles.contextScale(8192, 4096, 4096)).toBe(0.5);
    expect(ImageTiles.contextScale(8193, 4096, 4096)).toBe(0.25);
    expect(ImageTiles.contextScale(16384, 16384, 2048)).toBe(0.125);
    expect(ImageTiles.contextSize(8193, 4097, 0.25)).toEqual([2049, 1025]);
  });

  it("the context's guard band: at most an eighth of the longer side, in whole context texels, its scale fitting it", () => {
    expect(ImageTiles.context(240, 240, 128, 0)).toEqual({ scale: 0.5, guard: 0 });
    // 260 at a half past 128: a quarter, the band rounded up to 3 texels
    expect(ImageTiles.context(240, 240, 128, 10)).toEqual({ scale: 0.25, guard: 12 });
    // capped at 125, rounded up to 63 texels
    expect(ImageTiles.context(1000, 1000, 4096, 500)).toEqual({ scale: 0.5, guard: 126 });
    // the band's texels before the frame's: the crop starts a band's width before it, the frame's uv inset by it
    const view = ImageTiles.contextView(240, 240, 0.25, false, 12);
    expect([view.width, view.height]).toEqual([66, 66]);
    // shifted by (1 - 0.25) / 2 texels toward the first: a texel's center is its cell's first frame pixel's
    expect(view.crop).toEqual({ fullWidth: 60, fullHeight: 60, offsetX: -3.375, offsetY: -3.375 });
    expect(view.uv).toEqual([60 / 66, 60 / 66, 3.375 / 66, 3.375 / 66]);
    expect(view.cellUv).toEqual([60 / 66, 60 / 66, 3 / 66, 3 / 66]);
    expect(ImageTiles.contextView(240, 240, 0.25, true, 12).crop.offsetY).toBe(60 + 3 - 66 + 0.375);
  });

  it('pixels per world unit at the nearest depth drawn; a tile keeps a quarter of itself', () => {
    const v = { distance: 100, radius: 50, near: 1, fov: Math.PI / 2, frameHeight: 1000 } as const;
    expect(ImageTiles.pixelsPerUnit({ ...v, mode: 'perspective' })).toBeCloseTo(10);
    expect(ImageTiles.pixelsPerUnit({ ...v, mode: 'orthographic' })).toBeCloseTo(5);
    expect(ImageTiles.maxOverlap(4096)).toBe(1536);
  });

  it("the overlap's budget an eighth of the target, raised to what the tiles overlap anyway, at most `maxOverlap`", () => {
    expect(ImageTiles.overlapBudget(4096)).toBe(512);
    // within it: the eighth
    expect(ImageTiles.tileBudget(4096, () => 200)).toBe(512);
    // an effect reading no context takes 900 anyway: the others keep up to it in the tile
    expect(ImageTiles.tileBudget(4096, (b) => (b === 512 ? 900 : 0))).toBe(900);
    // past what a tile can overlap: `maxOverlap`
    expect(ImageTiles.tileBudget(4096, () => 2000)).toBe(1536);
  });
});

describe('the background an image has (`ImagePass.backgroundIn`)', () => {
  /** a 4 × 3 image of `bg`, the middle pixel `fg`, corner `at` set to `corner` where given */
  function image(bg: number[], fg: number[], at?: number, corner?: number[]) {
    const data = new Uint8Array(4 * 3 * 4);
    for (let i = 0; i < 12; ++i) data.set([...(i === at ? corner! : i === 5 ? fg : bg), 255], i * 4);
    return data;
  }

  it('is the corners where they agree (a tone-mapped background), within the tolerance', () => {
    expect(ImagePass.backgroundIn(image([118, 118, 118], [200, 0, 0]), 4, 3, 0x808080)).toBe(0x767676);
    expect(ImagePass.backgroundIn(image([118, 118, 118], [0, 0, 0], 11, [120, 117, 118]), 4, 3, 0x808080)).toBe(
      0x767676,
    );
  });

  it('is the fallback where the corners differ (something drawn over one)', () => {
    expect(ImagePass.backgroundIn(image([118, 118, 118], [0, 0, 0], 3, [200, 0, 0]), 4, 3, 0x808080)).toBe(0x808080);
  });
});
