/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A ring beside the linear section it leads (_spec/README.md "Render", Section layouts, Beside; Rings layout, Beside):
// a rings section with `beside: 'start'` whose window a tracks section follows is laid out at the start of that
// follower's band, its diameter the follower's tracks' height (`height: 'follower'`, else px), the follower's label
// column and tracks after it and a gap; the view's stacking skips it. Its placement and hit-testing are the rings
// layout's (`at`, `blockAt`), centred in its box; no title or labels unless the section says so. Its window is drawn
// as an arc over the rings in the accent, hit over the rings' band: its parts on the arc, the rest of the band
// `outside` (a press there centres the window: the viewer's `window` behavior). The tracks layout reaches this module
// through its door (`beside-hooks.ts`), loaded the first time a spec holds a beside section.

import type { ResolvedSection, ResolvedView } from '@molstar/seq-core/view';
import { fontSize, type RenderConfig } from '../config.js';
import { NoColor, type PassWriter } from '../draw-lists.js';
import type { Emphasis } from '../layer-type.js';
import type { SectionLayout } from '../tracks-types.js';
import type { RingPlacement, RingWindowParts } from './rings.js';
import type { PlaceContext, SectionLayoutType, WindowPart } from './types.js';

/** The gap between a beside ring and its follower's label column, px (fixed: the ring apart from the column). */
export const BesideGap = 4;
/**
 * The rings layout's `RingMetrics` its margin reads (a ring's margin and rim; a group's band), here by value: the rings
 * layout itself comes from the composition's layouts (`besideLayout`), never imported, so a composition that lists no
 * rings bundles none (and this chunk's import never pulls the rings layout into the first load).
 */
const RingMetrics = { margin: 4, rim: 12, groupBand: 16 } as const;
/** Room enough for a ring's widest side (its labels' room, its rim): the ring's own layout never narrows it. */
const SideRoom = 400;

/** The rings beside their followers in a view, and the order the stacking lays them in (each ring after its follower). */
export interface BesidePlan {
  /** A follower's ring, by the follower's address. */
  readonly ringOf: ReadonlyMap<string, ResolvedSection>;
  /** A ring's follower, by the ring's address. */
  readonly followerOf: ReadonlyMap<string, string>;
  readonly order: readonly ResolvedSection[];
}

const Plans = new WeakMap<ResolvedView, { names: string; plan: BesidePlan | undefined }>();

/**
 * The view's beside rings (kept by the resolved view and its layouts' names): each rings section with `beside` whose
 * window a shown tracks section follows (its first in the view, which takes one ring), laid out right after it.
 */
export function besidePlan(
  view: ResolvedView,
  layoutName: (s: ResolvedSection) => string,
  collapsed: (s: ResolvedSection) => boolean,
): BesidePlan | undefined {
  let names = '';
  for (const s of view.sections) names += `${layoutName(s)}${collapsed(s) ? '-' : ''} `;
  const kept = Plans.get(view);
  if (kept && kept.names === names) return kept.plan;
  const ringOf = new Map<string, ResolvedSection>();
  const followerOf = new Map<string, string>();
  for (const ring of view.sections) {
    if (ring.params.beside !== 'start' || layoutName(ring) !== 'rings' || collapsed(ring)) continue;
    const f = view.sections.find(
      (s) =>
        s.follow?.leader === ring.address &&
        layoutName(s) === 'tracks' &&
        !collapsed(s) &&
        !ringOf.has(s.address) &&
        !followerOf.has(s.address),
    );
    if (!f) continue;
    ringOf.set(f.address, ring);
    followerOf.set(ring.address, f.address);
  }
  let plan: BesidePlan | undefined;
  if (ringOf.size) {
    const order: ResolvedSection[] = [];
    for (const s of view.sections) {
      if (followerOf.has(s.address)) continue;
      order.push(s);
      const ring = ringOf.get(s.address);
      if (ring) order.push(ring);
    }
    plan = { ringOf, followerOf, order };
  }
  Plans.set(view, { names, plan });
  return plan;
}

/**
 * A beside ring's slot: its `height` in px, else its follower's height as last laid out (`height`: its header, a fold,
 * its rails), else its tracks' (their heights, paddings and gaps as sized: the view is laid out again once the follower
 * is), at most `rings.maxDiameter`. The ring drawn is at most the follower's height, centred on it.
 */
export function besideDiameter(
  ring: ResolvedSection,
  follower: ResolvedSection,
  heights: readonly number[] | undefined,
  config: RenderConfig,
  height?: number,
): number {
  const written = ring.params.height;
  let d = 0;
  if (typeof written === 'number' && written > 0) d = written;
  else if (height) d = height;
  else if (heights) {
    const tracks = follower.tracks;
    for (let j = 0; j < heights.length; j++) {
      const p = tracks[j]?.padding ?? config.trackPadding;
      d += (j ? config.trackGap : 0) + heights[j] + p.top + p.bottom;
    }
  }
  return Math.max(1, Math.min(config.rings.maxDiameter, d));
}

const Shifted = new WeakMap<RenderConfig, Map<number, RenderConfig>>();

/**
 * The follower's render config: its label column `shift` px later (`inset` grown; its page `shift` px wider, so its
 * right edge stays the view's). Kept by the base and the shift: a warm frame makes none.
 */
export function besideConfig(base: RenderConfig, shift: number): RenderConfig {
  let m = Shifted.get(base);
  if (!m) Shifted.set(base, (m = new Map()));
  let c = m.get(shift);
  if (!c) m.set(shift, (c = { ...base, inset: base.inset + shift }));
  return c;
}

/** The ring's section as laid out beside (its diameter, no title or labels unless it says so), kept by `d`. */
const AsBeside = new WeakMap<ResolvedSection, { d: number; s: ResolvedSection }>();
function asBeside(section: ResolvedSection, d: number): ResolvedSection {
  const kept = AsBeside.get(section);
  if (kept?.d === d) return kept.s;
  const p = section.params;
  const s: ResolvedSection = {
    ...section,
    params: { ...p, height: d, labels: p.labels ?? 'none', center: p.center ?? 'none' },
  };
  AsBeside.set(section, { d, s });
  return s;
}

const Inset = new WeakMap<RenderConfig, Map<number, RenderConfig>>();
function insetAt(base: RenderConfig, inset: number): RenderConfig {
  let m = Inset.get(base);
  if (!m) Inset.set(base, (m = new Map()));
  let c = m.get(inset);
  if (!c) m.set(inset, (c = { ...base, inset }));
  return c;
}

/**
 * The rim a beside ring's window is drawn and hit on, px: inside its square, outside its outer ring (a stacked ring's is
 * 12 px outside it); a tenth of the diameter, 6 to 12 px.
 */
export const besideRim = (d: number) => Math.min(RingMetrics.rim, Math.max(6, Math.round(d / 10)));

/**
 * The rings layout's placement with its centre at the box's (`ctx.box`: the ring's square in its follower's band, its
 * side the diameter): the ring's own place over a page as wide as twice the centre's x (its centre the page's middle),
 * an inset that leaves the diameter whole, the top raised by the ring's margin above its outer circle (the rings
 * layout's: its rim and margin, or with outside labels their room), then the box the square. The outer ring is the
 * square less its rim (`besideRim`) each side: the window's rim lies inside the square.
 */
function place(
  rings: Rings,
  section: ResolvedSection,
  ctx: PlaceContext,
  viewport: unknown,
  prev: RingPlacement | undefined,
) {
  const { box, config } = ctx;
  const d = box.height;
  const rim = besideRim(d);
  const beside = asBeside(section, Math.max(1, d - 2 * rim));
  const cx = box.x + d / 2;
  const outside = beside.params.labels !== 'none';
  const groups = section.groups && section.groups.length > 1 && outside ? RingMetrics.groupBand : 0;
  const rc = config.rings;
  const margin = outside
    ? rc.labelGap + 2 * groups + rc.leaderBend + fontSize(config.itemFont)
    : RingMetrics.margin + RingMetrics.rim;
  const p = rings.place(
    beside,
    {
      ...ctx,
      width: 2 * cx,
      config: insetAt(config, cx - d / 2 - SideRoom),
      box: { x: box.x, y: box.y + rim - margin, width: d, height: d },
    },
    viewport as never,
    prev,
  );
  p.box = { x: box.x, y: box.y, width: d, height: d };
  p.contentHeight = d;
  const s = p.strips;
  for (let i = 0; i < s.n; i++) {
    s.top[i] = box.y;
    s.height[i] = d;
  }
  return p;
}

const Extent = new Float64Array(4);

/**
 * The window as a stacked ring's (`drawRingWindow`): a faint sector over the rings, and on the rim (`besideRim`, inside
 * the square) its body in `seq-window` (the accent) and its grips, lit by the hovered part; idle a quiet outline.
 */
function drawWindow(
  parts: RingWindowParts,
  p: RingPlacement,
  s: SectionLayout,
  out: PassWriter,
  emphasis: Emphasis | undefined,
) {
  if (!p.windowShown || !p.strips.n) return;
  p.windowFrame();
  const h = emphasis?.hover;
  const lit = h?.target === 'window' && h.section === s.id ? h.part : undefined;
  const w = p.warp.writer(out);
  const g = w.args;
  if (p.windowActive) {
    const ink = s.tokens.colors['seq-window'];
    // a narrow window grows about its middle (the window's floor; no span on a ring's frame)
    Extent[0] = p.wx0;
    Extent[1] = p.wx1;
    Extent[2] = Number.NEGATIVE_INFINITY;
    Extent[3] = Number.POSITIVE_INFINITY;
    parts.floor(Extent, 0, s.config.navigator.window);
    g[0] = Extent[0];
    g[1] = 0;
    g[2] = Extent[1] - Extent[0];
    g[3] = p.depth;
    g[4] = ((ink & 0xffffff00) | Math.round(parts.fill * 0.5 * 255)) >>> 0;
    g[5] = NoColor;
    g[6] = 0;
    g[7] = 0;
    g[8] = 0;
    w.rectArgs();
  }
  const rim = besideRim(p.box.height);
  g[0] = p.wx0;
  g[1] = p.wx1;
  g[2] = -rim;
  g[3] = rim;
  parts.draw(w, p.windowActive, lit, s.tokens, s.config.navigator.window);
  p.warp.close(out);
}

/** A ring's placement (pending is none): read by its methods, never its class (the rings layout is not imported). */
const ringOf = (p: unknown): RingPlacement | undefined =>
  typeof (p as RingPlacement).windowFrame === 'function' ? (p as RingPlacement) : undefined;

/** The rings layout as the composition gives it: its window's drawing and parts with it (the built-in's). */
type Rings = SectionLayoutType<RingPlacement> & { readonly windowParts?: RingWindowParts };

const Layouts = new WeakMap<Rings, SectionLayoutType<RingPlacement>>();

/**
 * The beside ring's layout over the composition's rings layout (kept by it): the rings layout's, placed in its
 * follower's band; its window over the rings' band, hit there (its parts on the arc, `outside` elsewhere on the band: a
 * press centres the window), its labels as a ring's. A rings layout without the window's parts (a host's own) is
 * placed beside as it is.
 */
export function besideLayout(rings: Rings): SectionLayoutType<RingPlacement> {
  let made = Layouts.get(rings);
  if (made) return made;
  const parts = rings.windowParts;
  made = {
    ...rings,
    place: (section, ctx, viewport, prev) => place(rings, section, ctx, viewport, prev),
    chrome(s, pass, out, emphasis, strip, band) {
      const p = ringOf(s.placement);
      if (pass === 'window' && band < 0 && p && parts) drawWindow(parts, p, s, out, emphasis);
      else rings.chrome(s, pass, out, emphasis, strip, band);
    },
    hitChrome(s, x, y, hover, touch) {
      const p = ringOf(s.placement);
      if (!p || !parts) return rings.hitChrome?.(s, x, y, hover, touch);
      const i = p.fanAt(x, y, hover);
      if (i >= 0) return p.fan.hits[i];
      const k = p.labelAt(x, y);
      if (k >= 0) return p.labels.hits[p.labels.placed[k]];
      if (!p.strips.n || !p.windowShown || !p.warp.unmap(x, y)) return undefined;
      const fx = p.warp.px;
      const fy = p.warp.py;
      const rim = besideRim(p.box.height);
      if (fy < -rim || fy >= p.depth) return undefined;
      let part: WindowPart = 'outside';
      if (p.windowActive) {
        p.windowFrame();
        const c = p.circumference;
        const wc = s.config.navigator.window;
        part =
          parts.part(fx, fy, p.wx0, p.wx1, -rim, rim + p.depth, touch, wc) ??
          parts.part(fx + c, fy, p.wx0, p.wx1, -rim, rim + p.depth, touch, wc) ??
          parts.part(fx - c, fy, p.wx0, p.wx1, -rim, rim + p.depth, touch, wc) ??
          'outside';
      }
      return { layer: s.section.address, section: s.id, system: s.section.axis.system, target: 'window', part };
    },
  };
  Layouts.set(rings, made);
  return made;
}
