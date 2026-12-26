/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import {
  type GridPlacement,
  type Placement,
  PlacePoint,
  type Rail,
  type Hit as RenderHit,
  type SectionLayout,
} from '@molstar/seq-core/render';
import type { Hit } from '@molstar/seq-viewer/models';
import type { SeqViewer } from './viewer.js';
import { BridgeView } from '@molstar/seq-viewer/models/bridge-hooks';

/**
 * The last frame as the input reads it: the hit under a point, the section, the unit and the rails there. One hit record
 * and one point are reused.
 */
export class FrameProbe {
  /** The pointer is a finger (the last pointer event's kind): a window's hit is wider. */
  touch = false;
  /** What the last hit found, as the render gave it (a window's part lights from it). */
  renderHit: RenderHit | undefined;

  readonly hit: { -readonly [K in keyof Hit]: Hit[K] } = {} as never;
  /** A point the placement found, reused. */
  private readonly _point = new PlacePoint();
  /** A page point for a placement's `at`, which reads it from an array. */
  private readonly _at = new Float64Array(2);
  private _pageAt(x: number, y: number): Float64Array {
    this._at[0] = x;
    this._at[1] = y;
    return this._at;
  }

  constructor(private readonly viewer: SeqViewer) {}

  /** The hit under a point as the hover model takes it (the section is read from the layer), in the reused record. */
  hitAt(x: number, y: number): Hit | undefined {
    const h: RenderHit | undefined = this.viewer.hit(x, y, this.touch);
    this.renderHit = h;
    if (!h) return undefined;
    const out = this.hit as Record<string, unknown>;
    out.layer = h.layer;
    // a bridge's ribbon is in no section (its `section` the bridge's id): named, or its card finds no bridge
    out.section = h.bridge === undefined ? undefined : h.section;
    out.system = h.system;
    out.position = h.position;
    out.element = h.element;
    out.extent = h.extent;
    out.hull = h.hull;
    out.ySystem = h.ySystem;
    out.yPosition = h.yPosition;
    // the hit's own targets (_spec/behaviors.md "Input"): a window with its part, a gutter's or a header's row, a cell of
    // two axes, a tree node, a summary row, a header's slot, state or line; the rest read from what was hit
    out.target = h.target === 'break' ? undefined : h.target;
    out.part = h.part;
    out.navigator = h.navigator;
    // a block's hit: its positions on the block's own axis (a section of blocks on several systems)
    out.block = h.block;
    // a grid over blocks' cell: its y block too (the rect drag reads its units on the hit strip's blocks)
    out.yBlock = h.yBlock;
    // what a layer names within the position, for the targets that read it (a rows column cell: its value, which the
    // tip reads whole; a title's field; the hidden-columns chip): another's (a logo's letter) would make each move within
    // its position a new hover (the card re-armed, the announcer speaking again)
    const t = h.target;
    out.state =
      t === 'row' ||
      t === 'column-title' ||
      t === 'columns-hidden' ||
      t === 'group' ||
      t === 'run' ||
      t === 'header-slot' ||
      t === 'header-state' ||
      (t === 'window' && h.count !== undefined)
        ? h.state
        : undefined;
    out.members = h.members;
    // a run's count (its blocks: "one of 2,841"; the ruler rail's place over a run too)
    out.count = t === 'run' || t === 'window' ? h.count : undefined;
    return this.hit;
  }

  /** A placement's point under a page point; undefined where it finds none. */
  placed(p: Placement, x: number, y: number): PlacePoint | undefined {
    const pt = this._point;
    return p.at(this._pageAt(x, y), pt) ? pt : undefined;
  }

  /** A rows rail of the last frame, by its track's address. */
  rowsRailOf(track: string): Rail | undefined {
    for (const s of this.viewer.frame?.layout.sections ?? []) {
      for (const r of s.rowsRails ?? []) if (r.key === track) return r;
      for (const r of s.lanesRails ?? []) if (r.key === track) return r;
      if (s.sectionRail?.key === track) return s.sectionRail;
    }
    return undefined;
  }

  /** A section's rail in the last frame. */
  railOf(section: string): Rail | undefined {
    return this.sectionOf(section)?.rail;
  }

  /** A layer that links places (a pairs layer, an extension's ribbons): its hits are not a chromosome's. */
  isLink(section: string, layer: string): boolean {
    const type = this.layerTypeOf(section, layer);
    return type !== undefined && (type === 'pairs' || type.includes(':'));
  }

  /** The type name of a section's layer by its key (a scoped binding's), in the last frame. */
  layerTypeOf(section: string, key: string): string | undefined {
    const s = this.sectionOf(section);
    if (!s) return undefined;
    for (const l of s.sectionLays) if (l.key === key) return l.type.name;
    for (const t of s.tracks) for (const l of t.layers) if (l.key === key) return l.type.name;
    for (const ls of s.lays) for (const l of ls) if (l.key === key) return l.type.name;
    return undefined;
  }

  /** A section's layout in the last frame, by address. */
  sectionOf(section: string): SectionLayout | undefined {
    const sections = this.viewer.frame?.layout.sections;
    if (!sections) return undefined;
    for (let i = 0; i < sections.length; i++) if (sections[i].section.address === section) return sections[i];
    return undefined;
  }

  /** The section of the layout at a y (a pointer over its label, its tracks or the gaps within), by address. */
  sectionAt(y: number): string | undefined {
    const layout = this.viewer.frame?.layout;
    if (!layout) return undefined;
    // a pinned rail is the frame's foot's, past the sections (or over the foot of a section the frame clips)
    for (const s of layout.sections) {
      const rs = s.rails;
      for (let i = 0; rs && i < rs.length; i++)
        if (rs[i].pinned && y >= rs[i].top && y < rs[i].bottom) return s.section.address;
    }
    for (const s of layout.sections) if (y >= s.y && y < s.y + s.height) return s.section.address;
    return undefined;
  }

  /** The bridge whose band holds a y (the bridge chunk's): a drag or a wheel there moves both its sides. */
  bandAt(y: number): string | undefined {
    const layout = this.viewer.frame?.layout;
    return layout && BridgeView.parts?.bandAt(layout, y);
  }

  /**
   * The display unit under a page point on a section, from its placement in the last frame (_spec/behaviors.md "Input":
   * the layout's inverse, never the input's arithmetic): the nearest when between lines or in a gutter.
   */
  offsetAt(section: string, x: number, y: number): number | undefined {
    const p = this.viewer.placementOf(section);
    if (!p || !p.strips.n) return undefined;
    const o = p.offsetAt(x, y);
    return o >= 0 ? o : undefined;
  }

  /** The display unit down a grid's y under a page point (its plot's second axis), undefined elsewhere. */
  offsetYAt(section: string, x: number, y: number): number | undefined {
    const p = this.viewer.placementOf(section);
    const pt = p?.strips.n ? this.placed(p, x, y) : undefined;
    if (!p || !pt || pt.strip < 0) return undefined;
    const u = p.strips.ys[pt.strip]?.unitAt(pt.y);
    return u !== undefined && u >= 0 ? u : undefined;
  }

  /**
   * Whether a point is over a grid section's plot: its data box (x's extent, the blocks' gaps included) and the well's
   * height round its cells; never the label column or the y blocks' labels in it.
   */
  overPlot(section: string, x: number, y: number): boolean {
    // the grid layout by its registered name, never its class (a composition that lists no grid bundles none)
    const s = this.sectionOf(section);
    if (s?.layout.name !== 'grid' || !s.placement.strips.n) return false;
    const p = s.placement as GridPlacement;
    const r = p.xRow;
    const a = p.strips.axes[0];
    const x0 = r ? r.x0 : a.x0;
    const x1 = r ? r.x0 + r.width : a.x0 + a.width;
    const b = p.box;
    return x >= x0 && x < x1 && y >= b.y && y < b.y + b.height;
  }
}
