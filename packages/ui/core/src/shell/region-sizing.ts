/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { batch, type ReadonlyState, type State } from '@molstar/core/reactive';
import {
  arrangeGrid,
  type GroupNode,
  layoutIndex,
  nodeOf,
  regionHas,
  resizeNode,
  type ShellLayout,
  setAcross,
  setSizes,
  type ViewRef,
} from './layout.js';
import { CrowdedRule } from './crowded.js';
import type { Holds } from './holds.js';
import type { GroupShows } from './free-rect.js';
import { clampRegion, clampSizes } from './region-sizes.js';
import type { LayoutWrite } from './shell-moves.js';

const sizeOf = (l: ShellLayout, id: string) => (nodeOf(l, id) as GroupNode | undefined)?.size;

/** What the sizing reads of the model and does to it. */
export interface RegionSizingHost {
  readonly layout: ReadonlyState<ShellLayout>;
  readonly area: State<{ width: number; height: number }>;
  readonly width: State<number>;
  /** What holds changed of the layout: the crowded rule's among them (shell §2, Holds). */
  readonly holds: Holds;
  readonly groupShows: GroupShows;
  /** Whether the shell has the rail (shell §2.2): without it the right column folds to an edge strip. */
  readonly rail: boolean;
  /** The model's one layout write, of what the shell fits. */
  setLayout(layout: ShellLayout): void;
  /** The model's write of an operation (`LayoutWrite`); `fitted`: what it makes of the layout shown, with what gave way to it. */
  readonly write: (op: Parameters<LayoutWrite>[0], fitted?: ShellLayout) => void;
  /** Whether the write in flight is the person's act (the crowded rule's fold is then theirs: shell §3.3). */
  readonly personAct: () => boolean;
  /** Whether the shell is in its desktop mode (the crowded rule is the desktop layout's: shell §3.3, §3.7). */
  readonly desktop: () => boolean;
  /** Ends a maximize (a grid shows every pane). */
  unmaximize(): void;
  /** The region's box (shell §2.1, A grid over the free rectangle): the main area in `beside`, the docked parts' free rectangle in `over`. */
  readonly gridArea?: () => { readonly width: number; readonly height: number };
}

/**
 * The sizes of what is docked and of the main area's region (shell §2.1, §3.3), a collaborator of `ShellModel`: the
 * clamps against the shell's width and the main area's size (`region-sizes.ts`), the sizes a narrower shell took (kept
 * to give back), how views fit their nodes, a grid asked for before the main area was measured.
 */
export class RegionSizing {
  /**
   * The sizes a narrower shell took from docked nodes (`clampSizes`), by node: given back as the shell widens. Why: a
   * moment's narrow width (a page still laying out, a window dragged narrow) must not keep a panel at its least size.
   */
  readonly #wanted = new Map<string, number>();
  /**
   * The same of the region's panes, as the main area's size took them (`setArea`): what each had and what is left of it,
   * given back as the area grows, but to one whose size someone set since. Why: a panel a hold opens, or a window dragged
   * narrow, must not keep a pane at its least size.
   */
  readonly #paneSizes = new Map<string, { readonly want: number; readonly got: number }>();
  /** How views fit their nodes to their content (`setFitter`). */
  readonly #fitters = new Map<ViewRef, () => boolean>();
  /** A grid asked for before the main area had a size (`arrangeGrid`). */
  #gridPending: { columns?: number; order?: readonly ViewRef[] } | undefined;
  /** The side columns in the order they opened, and the column that folds when they crowd the main area (§3.3). */
  readonly #crowded: CrowdedRule;
  readonly #host: RegionSizingHost;

  constructor(host: RegionSizingHost) {
    this.#host = host;
    this.#crowded = new CrowdedRule(host.holds, host.rail);
  }

  /** The docked sizes kept within the shell's width (`clampSizes`). */
  clampSizes(l: ShellLayout): ShellLayout {
    return clampSizes(l, this.#host.width.value, this.#wanted, this.#host.groupShows, this.#host.rail);
  }

  /**
   * Every layout write passes through it: the crowded rule (shell §3.3: a side column folds when the open columns' least
   * sizes leave the main area under `MinMainSize`; the docked sizes clamped again when the open columns changed), then
   * the region's panes kept within the main area (`clampRegion`).
   */
  clampRegion(l: ShellLayout): ShellLayout {
    const { layout, width, groupShows } = this.#host;
    if (!this.#host.desktop()) return clampRegion(l, this.#host.area.value);
    const crowded = this.#crowded.apply(layout.value, l, width.value, groupShows, this.#host.personAct());
    const sized = crowded.changed ? this.clampSizes(crowded.layout) : crowded.layout;
    return clampRegion(sized, this.#host.area.value);
  }

  /** The layout as it is kept: the person's sizes, not what a narrower shell made of them for now, nothing held. */
  persisted(l: ShellLayout): ShellLayout {
    return this.#host.holds.given(this.widened(l));
  }

  /** `l` with the sizes a narrower shell took given back. */
  widened(l: ShellLayout): ShellLayout {
    return this.#widePanes(this.#wanted.size ? setSizes(l, this.#wanted) : l);
  }

  #widePanes(l: ShellLayout): ShellLayout {
    if (!this.#paneSizes.size) return l;
    const back = new Map<string, number>();
    for (const [id, { want, got }] of this.#paneSizes) if (sizeOf(l, id) === got) back.set(id, want);
    return back.size ? setSizes(l, back) : l;
  }

  /** The region's panes of `l` (`#widePanes`) kept within the main area, what they gave way kept. */
  #fitPanes(l: ShellLayout): ShellLayout {
    const next = clampRegion(l, this.#host.area.value);
    this.#paneSizes.clear();
    if (next === l) return l;
    for (const id of layoutIndex(l).nodes.keys()) {
      const want = sizeOf(l, id);
      const got = sizeOf(next, id);
      if (want !== undefined && got !== undefined && got !== want) this.#paneSizes.set(id, { want, got });
    }
    return next;
  }

  /** A whole layout fitted: the docked sizes to the shell's width, the region's panes to the main area. */
  fitted(l: ShellLayout): ShellLayout {
    return this.#fitPanes(this.clampSizes(l));
  }

  /** `next`, made of `l` (`widened`), fitted to the shell's width: a size it changed is what is wanted now. */
  refit(l: ShellLayout, next: ShellLayout): ShellLayout {
    for (const id of [...this.#wanted.keys()]) {
      if (sizeOf(l, id) !== sizeOf(next, id)) this.#wanted.delete(id);
    }
    return this.fitted(next);
  }

  /** A layout replaced: a grid asked for before the main area was measured was the layout's being replaced. */
  reset(): void {
    this.#gridPending = undefined;
    this.#wanted.clear();
    this.#paneSizes.clear();
    this.#crowded.reset();
  }

  /** The region's box a grid is even over (`gridArea`, else the main area). */
  #gridArea(): { readonly width: number; readonly height: number } {
    return this.#host.gridArea?.() ?? this.#host.area.value;
  }

  /** The region's panes as a grid, `order` its cells' views after the content (`grid`). */
  arrangeGrid(columns?: number, order?: readonly ViewRef[]): void {
    const { area, groupShows } = this.#host;
    batch(() => {
      this.#host.unmaximize();
      this.#paneSizes.clear();
      this.#host.write((l) => arrangeGrid(l, this.#gridArea(), columns, groupShows, order));
      // Asked before the main area was measured (an app arranging as it starts): arranged again at its first size.
      this.#gridPending = area.value.width > 0 ? undefined : { columns, order };
    });
  }

  /** Fits a node to its content: a view of it that fits itself (`setFitter`), else `measured`; whether either did. */
  fit(nodeId: string, measured?: number): boolean {
    const node = nodeOf(this.#host.layout.value, nodeId);
    const views = node?.kind === 'group' ? node.views : [];
    for (const ref of views) if (this.#fitters.get(ref)?.()) return true;
    if (measured === undefined) return false;
    this.resize(nodeId, measured);
    return true;
  }

  setFitter(ref: ViewRef, fit: () => boolean): () => void {
    this.#fitters.set(ref, fit);
    return () => {
      if (this.#fitters.get(ref) === fit) this.#fitters.delete(ref);
    };
  }

  /** A pane's kept length across its side (`setAcross`); none: it fits its content again. */
  resizeAcross(groupId: string, px: number | undefined): void {
    this.#host.write((l) => setAcross(l, groupId, px));
  }

  resize(nodeId: string, size: number): void {
    const from = this.#host.layout.value;
    const l = resizeNode(from, nodeId, size);
    // the person's size is what fits now: nothing an earlier clamp kept for this node comes back over it
    this.#wanted.delete(nodeId);
    const fitted = this.clampSizes(regionHas(l, nodeId) ? clampRegion(l, this.#host.area.value, nodeId) : l);
    const px = sizeOf(fitted, nodeId);
    // what shows is made already (a splitter's drag writes every frame)
    if (px !== undefined) this.#host.write((x) => (x === from ? l : resizeNode(x, nodeId, px)), fitted);
    this.#wanted.delete(nodeId);
    this.#paneSizes.delete(nodeId);
  }

  setWidth(width: number): void {
    if (width === this.#host.width.value) return;
    batch(() => {
      this.#host.width.set(width);
      // A narrower shell: a side column folds when the columns' least sizes crowd the main area (held: no undo step,
      // never saved, unfolded as it widens), the docked sizes give way so the main area keeps its least width.
      const l = this.#host.layout.value;
      const crowded = this.#host.desktop() ? this.#crowded.apply(l, l, width, this.#host.groupShows).layout : l;
      this.#host.setLayout(this.clampSizes(crowded));
    });
  }

  setArea(width: number, height: number): void {
    const a = this.#host.area.value;
    if (a.width === width && a.height === height) return;
    batch(() => {
      this.#host.area.set({ width, height });
      let l = this.#host.layout.value;
      if (this.#gridPending && width > 0) {
        const { columns, order } = this.#gridPending;
        l = arrangeGrid(l, this.#gridArea(), columns, this.#host.groupShows, order);
        this.#gridPending = undefined;
      }
      // The region's panes give way so the content keeps its least size (shell §2.1).
      this.#host.setLayout(this.#fitPanes(this.#widePanes(l)));
    });
  }
}
