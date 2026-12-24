/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a layout has of a part the shell is without (shell §2.2): kept aside, so nothing the shell shows or does meets it,
// and put back where the layout is kept.

import {
  type BandNode,
  findView,
  type LayoutNode,
  mainNode,
  normalize,
  removeView,
  setHidden,
  type ShellLayout,
  type ViewRef,
  type WindowNode,
} from './layout.js';
import { mapTree } from './layout-ops.js';

/** What was taken out of a stored layout. */
interface Aside {
  readonly windows: readonly WindowNode[];
  readonly bands: readonly BandNode[];
  /** Hidden among them. */
  readonly hidden: readonly ViewRef[];
  readonly railHidden: boolean;
}

/**
 * The windows, bands and hidden rail of a stored layout whose part the shell is without. A view that was in one counts as
 * closed: not placed, or hidden at its docked home (the person finds it where hidden views are), and it opens at its home
 * among what there is. While it is closed it is kept where the stored layout had it.
 */
export class LayoutAside {
  readonly #windows: boolean;
  readonly #bands: boolean;
  readonly #rail: boolean;
  #aside: Aside | undefined;

  constructor(has: (part: string) => boolean) {
    this.#windows = !has('windows');
    this.#bands = !has('bands');
    this.#rail = !has('rail');
  }

  /** `l` without windows and bands the shell has no part for (every write: a hold's own change may make one). */
  without(l: ShellLayout): ShellLayout {
    let next = l;
    if (this.#windows && next.windows.length) next = { ...next, windows: [] };
    if (this.#bands && mainNode(next).bands?.length) next = withBands(next, undefined);
    return next === l ? l : normalize(next);
  }

  /** A stored layout as the shell takes it; what it has of the missing parts is kept, in place of what was. */
  take(l: ShellLayout): ShellLayout {
    this.#aside = undefined;
    const windows = this.#windows ? l.windows : [];
    const bands = (this.#bands && mainNode(l).bands) || [];
    const railHidden = this.#rail && !l.rail;
    if (!windows.length && !bands.length && !railHidden) return l;
    const refs = new Set([...windows.map((w) => w.group), ...bands].flatMap((g) => g.views));
    this.#aside = { windows, bands, railHidden, hidden: l.hidden.filter((r) => refs.has(r)) };
    return this.without({ ...l, rail: l.rail || railHidden, hidden: l.hidden.filter((r) => !refs.has(r)) });
  }

  /** `l`, made of `before` by placing views: those kept aside are closed where they were placed. */
  closed(l: ShellLayout, before: ShellLayout): ShellLayout {
    let next = l;
    for (const ref of this.#refs())
      if (findView(next, ref) && !findView(before, ref)) next = setHidden(next, ref, true);
    return next;
  }

  /** `l` as it is kept: what is aside back in it, less the views that are open now elsewhere. */
  joined(l: ShellLayout): ShellLayout {
    const a = this.#aside;
    if (!a) return l;
    const open = (ref: ViewRef) => !!findView(l, ref) && !l.hidden.includes(ref);
    const left = <G extends WindowNode['group']>(g: G): G | undefined => {
      const views = g.views.filter((r) => !open(r));
      if (views.length === g.views.length) return g;
      return views.length
        ? { ...g, views, active: g.active && views.includes(g.active) ? g.active : views[0] }
        : undefined;
    };
    let next = l;
    for (const ref of this.#refs()) if (!open(ref) && findView(next, ref)) next = removeView(next, ref);
    const windows = a.windows.flatMap((w) => {
      const group = left(w.group);
      return group ? [group === w.group ? w : { ...w, group }] : [];
    });
    const bands = a.bands.flatMap((b) => left(b) ?? []);
    if (windows.length) next = { ...next, windows: [...next.windows, ...windows] };
    if (bands.length) next = withBands(next, bands);
    const hidden = a.hidden.filter((r) => !open(r));
    return {
      ...next,
      rail: next.rail && !a.railHidden,
      hidden: hidden.length ? [...next.hidden, ...hidden] : next.hidden,
    };
  }

  #refs(): readonly ViewRef[] {
    const a = this.#aside;
    return a ? [...a.windows.map((w) => w.group), ...a.bands].flatMap((g) => g.views) : [];
  }
}

function withBands(l: ShellLayout, bands: readonly BandNode[] | undefined): ShellLayout {
  const root = mapTree(l.root, (n: LayoutNode) => {
    if (n.kind !== 'main') return n;
    const { bands: _, ...main } = n;
    return bands ? { ...main, bands } : main;
  });
  return { ...l, root: root ?? l.root };
}
