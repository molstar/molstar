/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The grid layer (_spec/render-bridges.md "Render", The grid layer): a value per pair of positions drawn over a grid section's
// plot, x across (`ctx.axis`) and y down (`ctx.axisY`), its `color` channel at the value (by value over the grid's
// whole range, held). A cell of `grid.rectMinPx` and more is a rect with an outline; below, image tiles (256 × 256
// samples, never smoothed) from the shared reduction (`Pyramid`: square levels, factor 2, the layer's `aggregate`),
// built once from the held grid and kept by its version, at the level whose sample is at least a device pixel, in the
// shared image cache by (layer, level, tile, theme). While the view moves a frame builds at most `grid.buildBudget`
// samples and draws a coarser tile meanwhile, never empty; a settled frame builds the rest. A missing value is
// transparent: later layers over earlier merge. `triangle` keeps to the cells above (`upper`: y before x) or below the
// diagonal. The y path (`axes: 2`): the layer paints the emphasis on its y system (a row at each lit y, the crosshair,
// a selected rect), the strip paints x. A grid draws only on its own systems: on others it says so and draws nothing.

import { issueOf } from '@molstar/core/repr/tree';
import { theme as themeForm } from '@molstar/seq-core/lang';
import type { AccessPlan, GridData, StaticModel } from '@molstar/seq-core/resolve';
import type { ChannelName, Channel } from '@molstar/seq-core/theme/index';
import type { ResolvedLayer } from '@molstar/seq-core/view';
import type { AxisTransform } from './axis.js';
import { channelForms, channelId, channelLegends, Extents, type LayerChannels, PlainDatum } from './channels.js';
import type { RenderConfig } from './config.js';
import { grown, type ImageData, NoColor, type PassName, type PassWriter } from './draw-lists.js';
import { drawEmphasis, Ink, R, rect } from './grid-emphasis.js';
import { type GridRegion, layoutRegionGrid, type Placed } from './grid-region.js';
import { layerSource } from './layer-data.js';
import { ImageCache, ImageTile } from './images.js';
import { RenderIssues } from './issues.js';
import {
  type Box,
  type Emphasis,
  type Hit,
  type LayerType,
  type LayoutContext,
  type StoreReader,
  sectionId,
} from './layer-type.js';
import { Pyramid, pyramidLevelFor } from './pyramid.js';
import { keeps, StripKeep, stripKeep, type Triangle } from './triangle.js';
import type { SeqTokens } from './tokens.js';

/** The color channel's environment: its one field is the value. */
const ValueEnv = { numeric: (n: string) => n === 'value' };

/** The default color: by value, a continuous palette over the grid's range. */
const DefaultColor = themeForm.field('value', { list: false });

/** The crosshair's tint (the hover's ink at this opacity) over a lit row and column. */
export const CrossTint = 0.14;
/** The crosshair's edge: the hover's ink at this opacity, a hairline each side of its column and row. */
export const CrossEdge = 0.85;

export { keeps, type Triangle } from './triangle.js';

export interface GridPrep {
  readonly owner: string;
  readonly grid?: GridData;
  readonly xSystem: string;
  readonly ySystem: string;
  readonly triangle: Triangle;
  readonly channels: LayerChannels;
  /** The values' range (NaN with none): the color's domain is held to it. */
  readonly lo: number;
  readonly hi: number;
  /** Read by region (a source's grid): where (`grid-region.ts`). */
  readonly region?: GridRegion;
  /** The reduction's reducer (`aggregate`): a pyramid in display order over categorical axes reduces alike. */
  readonly reducer: 'mean' | 'max' | 'min';
  /**
   * The layer's reductions, by the orders and the strip's triangle (`GridLay.orderKey`): built when first drawn as tiles,
   * a few kept (one layer in a data-order and a tree-order section; a block against itself and pairs of blocks).
   */
  readonly pyramids: Map<string, Pyramid>;
  /**
   * Over an assembly: each sequence's name as its source lists it, by system; a strip (a block pair) reads its x
   * block's plan, its y block's name the region's (`yRegions`, made once a y block).
   */
  readonly over?: ReadonlyMap<string, AccessPlan>;
  readonly yRegions?: Map<string, GridRegion>;
}

type ScratchHit = { -readonly [K in keyof Hit]: Hit[K] };

const NoTiles: readonly Placed[] = [];

export class GridLay {
  key = '';
  section = '';
  sectionAddress = '';
  system = '';
  ySystem = '';
  box: Box = { x: 0, y: 0, width: 0, height: 0 };
  axis: AxisTransform | undefined;
  axisY: AxisTransform | undefined;
  tokens: SeqTokens | undefined;
  config: RenderConfig | undefined;
  triangle: Triangle = 'both';
  /** The triangle on this strip (`stripKeep`), and the ranks a cell is kept by: a categorical axis's, else the sign. */
  keep: StripKeep = StripKeep.All;
  rankX: Int32Array | undefined;
  rankY: Int32Array | undefined;
  signX = 1;
  signY = 1;
  /** The tiles' and the reduction's key part: the orders' versions and the strip's triangle (made when they change). */
  orderKey = '';
  orderVx = -1;
  orderVy = -1;
  orderT = '';
  /**
   * A strip of a grid over blocks on another pair of systems: nothing of the layer is drawn there, its emphasis neither
   * (the strip of its own pair draws it once).
   */
  off = false;
  grid: GridData | undefined;
  color: Channel | undefined;
  /** The color channel's id (`channelId`: moves with its held domain, its tokens): part of an image tile's key. */
  colorVersion = 0;
  readonly datum = new PlainDatum();
  readonly extents = new Extents();
  /** Cells as rects (`rectMinPx` and more): x, y, w, h each, and the fill. */
  n = 0;
  rx = new Float64Array(64);
  rc = new Uint32Array(16);
  /** Image tiles: their boxes (x, y, w, h each) and images. */
  readonly images: ImageData[] = [];
  readonly ib: number[] = [];
  /** A region grid's image tiles' clips (x, y, w, h each, parallel to `ib`): the part of each its axes show. */
  readonly ic: number[] = [];
  cache: ImageCache | undefined;
  /** The level the tiles were drawn at (−1: rects). */
  level = -1;
  /** A region grid: the level read (a cell's bin, `Hit.bin`), and its pending rects (x, y, w, h each). */
  region = false;
  binLevel = 1;
  readonly pend: number[] = [];
  /** A region grid's tiles drawn at the level read (a hover's value: `regionCellAt`). */
  tiles: readonly Placed[] = NoTiles;
  readonly scratch: ScratchHit = { layer: '', section: '', system: '' };
}

const OwnImages = new WeakMap<RenderConfig, ImageCache>();

function prepare(layer: ResolvedLayer, model: StaticModel): GridPrep {
  const owner = layer.data?.address ?? '';
  const a = model.annotations.get(owner);
  const t = layer.params.triangle;
  const triangle: Triangle = t === 'upper' || t === 'lower' ? t : 'both';
  const agg = layer.params.aggregate;
  const reducer = agg === 'max' || agg === 'min' ? agg : 'mean';
  const grid = a?.shape === 'grid' ? a.grid : undefined;
  let lo = Number.NaN;
  let hi = Number.NaN;
  if (grid) {
    const v = grid.values;
    for (let i = 0; i < v.length; i++) {
      const x = v[i];
      if (Number.isNaN(x)) continue;
      if (Number.isNaN(lo) || x < lo) lo = x;
      if (Number.isNaN(hi) || x > hi) hi = x;
    }
  }
  // a source's grid, read by region on its two systems (`grid-region.ts`)
  const src =
    !grid && a?.shape === 'grid' && (a.access?.kind === 'source' || a.bySystem) ? layerSource(model, layer) : undefined;
  const yName = a?.ySystem ? model.systems.get(a.ySystem)?.name : undefined;
  // over an assembly: the layer is on its x block's sequence; each strip's y block is its own (`layout`)
  const over = src && a?.bySystem;
  return {
    owner,
    ...(grid ? { grid } : {}),
    ...(src ? { region: { src, yName: yName ?? src.system } } : {}),
    ...(over ? { over, yRegions: new Map() } : {}),
    xSystem: over ? src.dataSystem : (a?.target ?? ''),
    ySystem: a?.ySystem ?? '',
    triangle,
    reducer,
    pyramids: new Map(),
    channels: channelForms(layer.theme),
    lo,
    hi,
  };
}

function say(ctx: LayoutContext, code: 'seq.render.layer.axes' | 'seq.render.grid.systems', message: string) {
  ctx.report(issueOf(RenderIssues, code, message, { address: ctx.key, hint: RenderIssues.codes[code].hint }));
}

/**
 * Whether a lay keeps cell (i, j) (_spec/render-bridges.md "Render", The grid layer: triangles): its strip's rule (`stripKeep`),
 * a cell by its display ranks (a categorical axis's rank, a reversed axis's position negated): the half above or below
 * the diagonal as drawn.
 */
export function keepsCell(lay: GridLay, i: number, j: number): boolean {
  if (lay.keep !== StripKeep.Cells) return lay.keep === StripKeep.All;
  const ri = lay.rankX ? lay.rankX[i] : lay.signX * i;
  const rj = lay.rankY ? lay.rankY[j] : lay.signY * j;
  return keeps(lay.triangle, ri, rj);
}

export const GridType: LayerType<GridPrep, GridLay> = {
  name: 'grid',
  axes: 2,
  prepare,

  layout(prep, ctx: LayoutContext, data, _overlay, prev?: GridLay): GridLay {
    const { axis, box, config, tokens } = ctx;
    const lay = prev ?? new GridLay();
    lay.key = ctx.key;
    lay.section = sectionId(ctx.section);
    lay.sectionAddress = ctx.section.address;
    lay.system = axis.system;
    lay.ySystem = ctx.axisY?.system ?? prep.ySystem;
    lay.box = box;
    lay.axis = axis;
    lay.axisY = ctx.axisY;
    lay.tokens = tokens;
    lay.config = config;
    lay.triangle = prep.triangle;
    lay.n = 0;
    lay.off = false;
    lay.images.length = 0;
    lay.ib.length = 0;
    lay.ic.length = 0;
    lay.level = -1;
    lay.grid = undefined;
    lay.region = prep.region !== undefined;
    lay.binLevel = 1;
    lay.pend.length = 0;
    lay.tiles = NoTiles;
    if (ctx.images) lay.cache = ctx.images;
    else if (!lay.cache) {
      let own = OwnImages.get(config);
      if (!own) OwnImages.set(config, (own = new ImageCache(config.imageBytes)));
      lay.cache = own;
    }
    const ay = ctx.axisY;
    if (!ay) {
      say(ctx, 'seq.render.layer.axes', 'A grid layer draws in a grid section only');
      return lay;
    }
    // the triangle on this strip: by display ranks, never across two systems or two sections
    lay.keep = stripKeep(prep.triangle, ctx);
    lay.rankX = axis.members?.rank;
    lay.rankY = ay.members?.rank;
    lay.signX = axis.dir;
    lay.signY = ay.dir;
    const vx = axis.members?.version ?? 0;
    const vy = ay.members?.version ?? 0;
    const t = lay.keep === StripKeep.Cells ? prep.triangle : lay.keep === StripKeep.All ? 'both' : 'none';
    if (vx !== lay.orderVx || vy !== lay.orderVy || t !== lay.orderT) {
      lay.orderVx = vx;
      lay.orderVy = vy;
      lay.orderT = t;
      lay.orderKey = `@${vx}.${vy}.${axis.dir}.${ay.dir}|${t}`;
    }
    if (!prep.grid && !prep.region) return lay;
    // over an assembly: any pair of its blocks, the y block's plan naming the region's y
    const yPlan = prep.over?.get(ay.system);
    if (prep.over && prep.region && yPlan && prep.xSystem === axis.system) {
      // a pair of blocks the source serves no grid on (its coverage lists each x's y systems, a symmetric one each
      // pair once, the other mirrored): nothing to read
      const shape = data
        .coverage(prep.region.src.source)
        ?.shapes.find((s) => s.shape === 'grid' && s.system === prep.region!.src.system);
      if (Array.isArray(shape?.y) && !shape.symmetric && !shape.y.includes(yPlan.system)) {
        lay.off = true;
        return lay;
      }
      let r = prep.yRegions!.get(ay.system);
      if (!r) prep.yRegions!.set(ay.system, (r = { src: prep.region.src, yName: yPlan.system }));
      lay.ySystem = ay.system;
      layoutRegion(lay, prep, r, ctx, data, axis, ay);
      return lay;
    }
    if (prep.xSystem !== axis.system || prep.ySystem !== ay.system) {
      // a grid over blocks is a strip a pair of blocks: a grid draws on the pairs of its own systems only, silently
      if (!ctx.section.blocks)
        say(ctx, 'seq.render.grid.systems', 'The grid is not on its section’s two systems: it is not drawn');
      else lay.off = true;
      return lay;
    }
    lay.grid = prep.grid;
    if (prep.region) {
      layoutRegion(lay, prep, prep.region, ctx, data, axis, ay);
      return lay;
    }
    const color = prep.channels.get('color' as ChannelName, DefaultColor, ctx, ValueEnv);
    if (color !== lay.color) {
      lay.color = color;
      lay.colorVersion = channelId(color);
    }
    // the color's open domain is the grid's whole range, held: a tile's colors never shimmer with the view
    lay.extents.reset([color]);
    if (lay.extents.any && !Number.isNaN(prep.lo)) {
      lay.datum.value = prep.lo;
      lay.extents.add(lay.datum);
      lay.datum.value = prep.hi;
      lay.extents.add(lay.datum);
      lay.extents.flush(ctx.theme);
    }
    if (Math.min(axis.scale, ay.scale) >= config.grid.rectMinPx) layoutRects(lay, prep, axis, ay);
    else layoutImages(lay, prep, ctx, axis, ay);
    return lay;
  },

  draw(lay, pass: PassName, out: PassWriter, emphasis?: Emphasis) {
    if (!lay.axis || !lay.axisY || !lay.tokens || !lay.config || lay.off) return;
    switch (pass) {
      case 'data':
        drawData(lay, out);
        break;
      case 'highlight':
      case 'selection':
      case 'hover':
      case 'cursor':
        if (emphasis) drawEmphasis(lay, pass, out, emphasis);
        break;
    }
  },

  hit(lay, at) {
    const a = lay.axis;
    const ay = lay.axisY;
    if (!a || !ay || (!lay.grid && !lay.region)) return undefined;
    const i = a.positionOf(at, 0);
    const j = ay.positionOf(at, 1);
    // the cell under the point, drawn or not (a triangle's other half, a missing value): a plot's every point is a cell
    if (i < 0 || j < 0) return undefined;
    const h = lay.scratch;
    h.layer = lay.key;
    h.section = lay.section;
    h.system = lay.system;
    h.position = i;
    h.ySystem = lay.ySystem;
    h.yPosition = j;
    h.target = 'cell';
    h.bin = lay.binLevel > 1 ? lay.binLevel : undefined;
    return h;
  },

  legend(lay, options) {
    return channelLegends([lay.color], { ...options, layer: lay.key });
  },
};

/** A region grid's layout: its color channel, then its tiles (`grid-region.ts`). */
function layoutRegion(
  lay: GridLay,
  prep: GridPrep,
  region: GridRegion,
  ctx: LayoutContext,
  data: StoreReader,
  axis: AxisTransform,
  ay: AxisTransform,
) {
  const color = prep.channels.get('color' as ChannelName, DefaultColor, ctx, ValueEnv);
  if (color !== lay.color) {
    lay.color = color;
    lay.colorVersion = channelId(color);
  }
  lay.extents.reset([color]);
  layoutRegionGrid(lay, prep, region, ctx, data, axis, ay);
}

/** The color of a value (missing: none), by a lay's color channel (a grid's, a matrix's). */
export function colorOf(lay: { readonly color: Channel | undefined; readonly datum: PlainDatum }, v: number): number {
  if (Number.isNaN(v) || !lay.color) return NoColor;
  lay.datum.value = v;
  const c = lay.color.at(lay.datum);
  return typeof c === 'number' ? c : NoColor;
}

/** Every cell in view as a rect (few: each at least `rectMinPx` on both axes). */
function layoutRects(lay: GridLay, prep: GridPrep, a: AxisTransform, ay: AxisTransform) {
  const g = prep.grid!;
  const i0 = Math.floor(a.u0);
  const i1 = Math.ceil(a.u1);
  const j0 = Math.floor(ay.u0);
  const j1 = Math.ceil(ay.u1);
  // a cell part out of view is cut at the axes' edges (a block's, on a grid over blocks): no rect past them
  const xa = a.x0;
  const xb = a.x0 + a.width;
  const ya = ay.x0;
  const yb = ay.x0 + ay.width;
  for (let ui = i0; ui < i1; ui++) {
    const i = a.elementAtUnit(ui + 0.5);
    if (i < 0 || i >= g.nx || !a.cell(i)) continue;
    const x0 = Math.max(xa, Math.min(a.sx0, a.sx1));
    const w = Math.min(xb, Math.max(a.sx0, a.sx1)) - x0;
    if (!(w > 0)) continue;
    for (let uj = j0; uj < j1; uj++) {
      const j = ay.elementAtUnit(uj + 0.5);
      if (j < 0 || j >= g.ny || !keepsCell(lay, i, j) || !ay.cell(j)) continue;
      const y0 = Math.max(ya, Math.min(ay.sx0, ay.sx1));
      const h = Math.min(yb, Math.max(ay.sx0, ay.sx1)) - y0;
      if (!(h > 0)) continue;
      const c = colorOf(lay, g.values[i * g.ny + j]);
      if (c === NoColor) continue;
      const k = lay.n++;
      lay.rx = grown(lay.rx, 4 * k + 4);
      lay.rc = grown(lay.rc, k + 1);
      lay.rx[4 * k] = x0;
      lay.rx[4 * k + 1] = y0;
      lay.rx[4 * k + 2] = w;
      lay.rx[4 * k + 3] = h;
      lay.rc[k] = c;
    }
  }
}

/** A position's sample range on an axis's view: the first and past the last position in view. */
function viewRange(a: AxisTransform, n: number, out: Int32Array, o: number) {
  if (a.members) {
    // display offsets: the units in view
    out[o] = Math.max(0, Math.floor(a.u0));
    out[o + 1] = Math.min(n, Math.ceil(a.u1));
    return;
  }
  const p0 = a.elementAtUnit(Math.max(a.u0, 0));
  const p1 = a.elementAtUnit(Math.max(a.u0, a.u1 - 1e-6));
  const lo = Math.max(0, Math.min(p0 < 0 ? 0 : p0, p1 < 0 ? n - 1 : p1));
  const hi = Math.min(n, Math.max(p0 < 0 ? 0 : p0, p1 < 0 ? n - 1 : p1) + 1);
  out[o] = lo;
  out[o + 1] = hi;
}

const Range = new Int32Array(4);

/**
 * The image tiles in view at the level whose sample is at least a device pixel on both axes, each from the cache or
 * built into it; past the frame's budget while the view moves, the coarser level's tile there (built if none is held).
 */
function layoutImages(lay: GridLay, prep: GridPrep, ctx: LayoutContext, a: AxisTransform, ay: AxisTransform) {
  const g = prep.grid!;
  if (lay.keep === StripKeep.None) return;
  const pyr = orderedPyramid(lay, prep, a, ay);
  const cache = lay.cache!;
  const tokens = ctx.tokens;
  const want = pyramidLevelFor(Math.max(1 / a.devicePx, 1 / ay.devicePx), 2);
  const top = pyr.levels('rows') > pyr.levels('columns') ? pyr.levels('rows') : pyr.levels('columns');
  const L = Math.min(want, top - 1);
  lay.level = L;
  viewRange(a, g.nx, Range, 0);
  viewRange(ay, g.ny, Range, 2);
  const order = lay.orderKey;
  let budget = ctx.settled ? Number.POSITIVE_INFINITY : ctx.config.grid.buildBudget;
  let lastCoarse = '';
  const f = 2 ** L;
  const side = ImageTile * f;
  for (let ti = Math.floor(Range[0] / side); ti * side < Range[1]; ti++)
    for (let tj = Math.floor(Range[2] / side); tj * side < Range[3]; tj++) {
      let level = L;
      let key = tileKey(lay, pyr, tokens.version, level, ti, tj, order);
      let img = cache.get(key);
      let tx = ti;
      let ty = tj;
      if (!img) {
        const cost = tileCost(pyr, level, ti, tj);
        if (cost > budget) {
          // a coarser level's tile over this one meanwhile: the first held, else the first the budget builds, else the
          // coarsest (one sample's worth: never empty); drawn once
          for (let c = L + 1; c < top; c++) {
            const k = 2 ** (c - L);
            const ci = Math.floor(ti / k);
            const cj = Math.floor(tj / k);
            const ck = tileKey(lay, pyr, tokens.version, c, ci, cj, order);
            const held = cache.get(ck);
            const fits = !held && tileCost(pyr, c, ci, cj) <= budget;
            if (held || fits || c === top - 1) {
              if (fits) budget -= tileCost(pyr, c, ci, cj);
              level = c;
              tx = ci;
              ty = cj;
              key = ck;
              img = held;
              break;
            }
          }
          if (key === lastCoarse) continue;
          lastCoarse = key;
        } else budget -= cost;
      }
      if (!img) {
        img = buildTile(lay, pyr, cache, level, tx, ty);
        if (!img) continue;
        cache.put(key, img);
      }
      placeTile(lay, g, a, ay, level, tx, ty, img);
    }
}

/** The samples a tile of a level holds. */
function tileCost(pyr: Pyramid, level: number, ti: number, tj: number): number {
  const lv = pyr.level(level);
  return (
    Math.max(0, Math.min(ImageTile, lv.rows - ti * ImageTile)) *
    Math.max(0, Math.min(ImageTile, lv.columns - tj * ImageTile))
  );
}

function tileKey(
  lay: GridLay,
  pyr: Pyramid,
  tokens: number,
  level: number,
  ti: number,
  tj: number,
  order: string,
): string {
  return `${lay.key}|${level}|${ti}.${tj}|${pyr.version}${order}|${lay.colorVersion}.${tokens}`;
}

/** The reductions a layer keeps (its orders and strips' triangles). */
const KeptPyramids = 4;

/**
 * The reduction the tiles read (_spec/render-bridges.md "Render", The grid layer: categorical axes), built when first drawn as
 * tiles (a grid drawn as rects builds none): over positions the grid's own, over a categorical axis the values in
 * display order (a member at its rank), reduced alike; a triangle's over its own cells alone (the others missing, so a
 * coarse sample on the diagonal keeps its half); kept while the orders are.
 */
function orderedPyramid(lay: GridLay, prep: GridPrep, a: AxisTransform, ay: AxisTransform): Pyramid {
  const mx = a.members;
  const my = ay.members;
  const g = prep.grid!;
  const key = lay.orderKey;
  const kept = prep.pyramids.get(key);
  if (kept) return kept;
  const v = new Float32Array(g.nx * g.ny);
  for (let dx = 0; dx < g.nx; dx++) {
    const i = mx ? mx.order[dx] : dx;
    for (let dy = 0; dy < g.ny; dy++) {
      const j = my ? my.order[dy] : dy;
      v[dx * g.ny + dy] = keepsCell(lay, i, j) ? g.values[i * g.ny + j] : Number.NaN;
    }
  }
  const pyramid = new Pyramid({ factor: 2, pairing: 'square', reducer: prep.reducer });
  pyramid.setValues(g.nx, g.ny, v);
  if (prep.pyramids.size >= KeptPyramids) prep.pyramids.delete(prep.pyramids.keys().next().value!);
  prep.pyramids.set(key, pyramid);
  return pyramid;
}

/**
 * A tile's image: x samples across, y samples down, in display order (a reversed axis's samples right to left); a
 * sample outside the triangle or missing is transparent.
 */
function buildTile(
  lay: GridLay,
  pyr: Pyramid,
  cache: ImageCache,
  level: number,
  ti: number,
  tj: number,
): ImageData | undefined {
  const lv = pyr.level(level);
  const w = Math.min(ImageTile, lv.rows - ti * ImageTile);
  const h = Math.min(ImageTile, lv.columns - tj * ImageTile);
  if (w <= 0 || h <= 0) return undefined;
  const img = cache.slot(w, h);
  const d = img.data;
  const flipX = lay.axis!.dir === -1;
  const flipY = lay.axisY!.dir === -1;
  for (let r = 0; r < h; r++) {
    const sy = tj * ImageTile + r;
    const row = flipY ? h - 1 - r : r;
    for (let c = 0; c < w; c++) {
      const sx = ti * ImageTile + c;
      const q = 4 * (row * w + (flipX ? w - 1 - c : c));
      // the pyramid of a triangle holds its own cells alone (a sample of none of them is missing)
      const fill = colorOf(lay, lv.values[sx * lv.columns + sy]);
      if (fill === NoColor) {
        d[q] = d[q + 1] = d[q + 2] = d[q + 3] = 0;
        continue;
      }
      d[q] = fill >>> 24;
      d[q + 1] = (fill >>> 16) & 0xff;
      d[q + 2] = (fill >>> 8) & 0xff;
      d[q + 3] = fill & 0xff;
    }
  }
  return img;
}

/** A tile's box on the plot: the positions its samples cover on each axis, through the transforms. */
function placeTile(
  lay: GridLay,
  g: GridData,
  a: AxisTransform,
  ay: AxisTransform,
  level: number,
  ti: number,
  tj: number,
  img: ImageData,
) {
  const f = 2 ** level;
  const xs = Math.min(ti * ImageTile * f, g.nx);
  const xe = Math.min(xs + img.width * f, g.nx);
  const ys = Math.min(tj * ImageTile * f, g.ny);
  const ye = Math.min(ys + img.height * f, g.ny);
  // the edges on the device grid: two tiles meeting at a fractional pixel would each antialias it, a seam the page
  // shows through (a thin line where a tile ends)
  const d = a.dpr;
  // over a categorical axis the samples are in display order: a sample's offset is its unit
  const x0 = Math.round((a.members ? a.xOfUnit(xs) : a.x(xs)) * d) / d;
  const x1 = Math.round((a.members ? a.xOfUnit(xe) : a.x(xe)) * d) / d;
  const y0 = Math.round((ay.members ? ay.xOfUnit(ys) : ay.x(ys)) * d) / d;
  const y1 = Math.round((ay.members ? ay.xOfUnit(ye) : ay.x(ye)) * d) / d;
  if (Number.isNaN(x0) || Number.isNaN(x1) || Number.isNaN(y0) || Number.isNaN(y1)) return;
  lay.images.push(img);
  lay.ib.push(Math.min(x0, x1), Math.min(y0, y1), Math.abs(x1 - x0), Math.abs(y1 - y0));
}

function drawData(lay: GridLay, out: PassWriter) {
  const g = out.args;
  // a region grid's tiles not loaded, none held under them: the pending fill (loading, never empty)
  if (lay.pend.length) {
    const pending = lay.tokens!.colors['seq-pending'];
    for (let k = 0; k + 3 < lay.pend.length; k += 4)
      out.fill(lay.pend[k], lay.pend[k + 1], lay.pend[k + 2], lay.pend[k + 3], pending);
  }
  for (let k = 0; k < lay.images.length; k++) {
    // a region tile clipped to the part its axes show (its cells at their true positions)
    const clipped = 4 * k < lay.ic.length;
    if (clipped) out.clip(lay.ic[4 * k], lay.ic[4 * k + 1], lay.ic[4 * k + 2], lay.ic[4 * k + 3]);
    g[0] = lay.ib[4 * k];
    g[1] = lay.ib[4 * k + 1];
    g[2] = lay.ib[4 * k + 2];
    g[3] = lay.ib[4 * k + 3];
    out.imageArgs(lay.images[k]);
    if (clipped) out.unclip();
  }
  // rects with a thin outline in the page's ink: cells read apart
  const line = lay.tokens!.colors['msui-bg'];
  const dpr = lay.axis!.dpr;
  Ink[1] = line;
  Ink[2] = 1 / dpr;
  for (let k = 0; k < lay.n; k++) {
    R[0] = lay.rx[4 * k];
    R[1] = lay.rx[4 * k + 1];
    R[2] = lay.rx[4 * k + 2];
    R[3] = lay.rx[4 * k + 3];
    Ink[0] = lay.rc[k];
    rect(out);
  }
}

export { type GridSummary, gridSummary } from './grid-summary.js';
