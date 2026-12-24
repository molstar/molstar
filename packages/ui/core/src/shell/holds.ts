/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What holds change of a layout and what they give back (shell §2, Holds). A layout is read as named parts (the rail, a
// view's place and whether it is hidden, a group's open view and fold, a size, a window's rectangle): a hold claims the
// parts its change changed, each with the value it wants; under them lies the base, what each part is without any hold.
// So holds let go in any order, and a part someone else moved since is no longer any hold's. Values only: the model
// writes the layouts it is given (`shell-holds.ts`).

import {
  bandOf,
  bandsOf,
  type BandNode,
  containsLeaf,
  findGroup,
  findView,
  type GroupNode,
  homeOf,
  edgeOf,
  isBand,
  layoutIndex,
  type LayoutNode,
  moveView,
  nodeOf,
  normalize,
  placedViews,
  type Rect,
  removeView,
  setFold,
  type ShellLayout,
  type Side,
  type SplitNode,
  type ViewRef,
} from './layout.js';
import { mapTree } from './layout-ops.js';

type Kind = 'rail' | 'place' | 'hidden' | 'active' | 'fold' | 'size' | 'across' | 'mode' | 'folded' | 'rect';

/** A part of a layout: its kind and whose it is (a view's ref, a group's or a split's id). */
type PartKey = `${Kind}:${string}`;

const kindOf = (key: PartKey) => key.slice(0, key.indexOf(':')) as Kind;
const idOf = (key: PartKey) => key.slice(key.indexOf(':') + 1);

/** A part's value, and the layout it was read from (what puts a view's place back reads its neighbours there). */
interface Claim {
  readonly value: unknown;
  readonly from: ShellLayout;
}

/** What one hold changed: the parts it claims, in the order it claimed them. */
export class Held {
  readonly name: string;
  /** @internal */
  readonly claims = new Map<PartKey, Claim>();
  /** @internal Whether it moved something: a view, or the order of two groups. */
  moved = false;

  constructor(name: string) {
    this.name = name;
  }

  /** Whether it holds anything now. */
  get holds(): boolean {
    return this.claims.size > 0;
  }
}

/** The claims at one time (an undo step keeps them with its layout), opaque to its keeper. */
export interface HeldClaims {
  /** @internal */
  readonly of: ReadonlyMap<Held, { readonly claims: ReadonlyMap<PartKey, Claim>; readonly moved: boolean }>;
  /** @internal */
  readonly base: ReadonlyMap<PartKey, Claim>;
  /** @internal */
  readonly shape: Shape | undefined;
}

/** The structure before the first hold that moved something, and as holds left it: untouched since, it comes back whole. */
interface Shape {
  readonly was: ShellLayout;
  readonly now: string;
}

/** The claims of every hold on a layout, the last hold on top (shell §2, Holds). */
export class Holds {
  /** The holds, in the order they began: where two claim a part, the last one's value shows. */
  readonly #holds: Held[] = [];
  /** What each claimed part is without any hold. */
  readonly #base = new Map<PartKey, Claim>();
  #shape: Shape | undefined;
  #taken = 0;
  /** What layouts are without any hold (`given`), kept while no claim changes: a drag's readers ask it a frame. */
  #given = new WeakMap<ShellLayout, ShellLayout>();

  /** How often someone else took what a hold had: a number that grows. */
  get taken(): number {
    return this.#taken;
  }

  begin(name: string): Held {
    const h = new Held(name);
    this.#holds.push(h);
    return h;
  }

  /** Whether `h` still holds a group's fold. */
  holdsFold(h: Held, groupId: string): boolean {
    return h.claims.has(`fold:${groupId}`);
  }

  /**
   * `l` as `change` makes it, what it changed claimed by `h`. The change is also asked of the layout without any hold:
   * what it would change there is claimed too, so what two holds both want stays while either lasts. A fold it makes is
   * the shell's (`by: 'shell'`): a part that wakes leaves it, a saved layout never has it. `fit`: what the shell makes
   * of the change (a cap), the hold's too.
   */
  hold(
    h: Held,
    l: ShellLayout,
    change: (l: ShellLayout) => ShellLayout,
    fit: (l: ShellLayout) => ShellLayout = (x) => x,
  ): ShellLayout {
    const next = shellFolds(l, fit(change(l)));
    if (next !== l) this.#touch();
    const under = this.#base.size ? this.given(l) : undefined;
    const wanted = under && shellFolds(under, change(under));
    const was = shapeOf(l);
    const now = shapeOf(next);
    if (this.#shape) this.#shape = this.#shape.now === was ? { was: this.#shape.was, now } : undefined;
    else if (now !== was && !this.#moved()) this.#shape = { was: l, now };
    if (now !== was) h.moved = true;
    for (const key of changed(l, next)) this.#claim(h, key, l, next);
    if (under && wanted) {
      for (const key of changed(under, wanted)) {
        if (!h.claims.has(key) && same(read(next, key), read(wanted, key))) this.#claim(h, key, under, next);
      }
    }
    return next;
  }

  #claim(h: Held, key: PartKey, before: ShellLayout, after: ShellLayout): void {
    if (!this.#base.has(key)) this.#base.set(key, { value: read(before, key), from: before });
    h.claims.set(key, { value: read(after, key), from: after });
  }

  #moved(): boolean {
    return this.#holds.some((h) => h.moved);
  }

  /** `l` without what `h` changed: each part it still claims as the hold under it wants it, else as it was. `h` ends. */
  release(h: Held, l: ShellLayout): ShellLayout {
    const i = this.#holds.indexOf(h);
    if (i < 0) return l;
    this.#holds.splice(i, 1);
    return this.letGo(h, l);
  }

  /** `release` of what `h` claims now, `h` going on (the crowded rule's, as room comes back). */
  letGo(h: Held, l: ShellLayout): ShellLayout {
    const back = new Map<PartKey, Claim>();
    for (const key of h.claims.keys()) {
      back.set(key, this.#top(key, h) ?? this.#base.get(key)!);
    }
    h.claims.clear();
    h.moved = false;
    this.#sweep();
    this.#touch();
    // nothing moved by another hold is left: the structure as it was before the first
    const whole = this.#moved() ? undefined : this.#shape;
    const next = give(l, back, whole);
    this.#shape =
      this.#shape && !whole && shapeOf(l) === this.#shape.now ? { ...this.#shape, now: shapeOf(next) } : undefined;
    return next;
  }

  /** A part as the last hold but `but` wants it. */
  #top(key: PartKey, but?: Held): Claim | undefined {
    for (let i = this.#holds.length - 1; i >= 0; i--) {
      const c = this.#holds[i] === but ? undefined : this.#holds[i].claims.get(key);
      if (c) return c;
    }
    return undefined;
  }

  /** The base of parts no hold claims, forgotten. */
  #sweep(): void {
    for (const key of [...this.#base.keys()]) if (!this.#top(key)) this.#base.delete(key);
  }

  /** `l` as it is without any hold (what is saved, and an undo step's): the same value when nothing is held. */
  given(l: ShellLayout): ShellLayout {
    if (!this.active) return l;
    let g = this.#given.get(l);
    if (!g) {
      g = give(l, this.#base, this.#shape);
      this.#given.set(l, g);
    }
    return g;
  }

  /** Whether anything of the layout is held. */
  get active(): boolean {
    return this.#base.size > 0 || !!this.#shape;
  }

  /** A claim or the base changed: what was given back is made again. */
  #touch(): void {
    this.#given = new WeakMap();
  }

  /**
   * A write that is no hold's. `takes`: what it changed of a held part is its writer's now, and no hold gives it back
   * (the shell's own fits take nothing).
   */
  follow(prev: ShellLayout, next: ShellLayout, takes: boolean): void {
    if (prev === next || !this.active) return;
    if (this.#shape && shapeOf(prev) !== shapeOf(next)) {
      this.#shape = undefined;
      this.#touch();
    }
    if (!takes) return;
    for (const key of [...this.#base.keys()]) if (!same(read(prev, key), read(next, key))) this.#take(key);
  }

  #take(key: PartKey): void {
    if (!this.#base.has(key)) return;
    this.#taken++;
    this.#forget(key);
  }

  #forget(key: PartKey): void {
    this.#touch();
    for (const h of this.#holds) h.claims.delete(key);
    this.#base.delete(key);
  }

  /** A group's fold is no hold's any more (the person's act folded it for good). */
  takeFold(groupId: string): void {
    this.#take(`fold:${groupId}`);
  }

  /**
   * What an operation makes of the layout without the holds, theirs to give back: a part it finds as it asks because a
   * hold made it so (a view hidden, closed now; a group folded that rests now) is as it says once the hold lets go.
   * What it changes of the layout shown is its writer's anyway (`follow`).
   */
  under(l: ShellLayout, op: (l: ShellLayout) => ShellLayout): void {
    if (!this.active) return;
    const was = this.given(l);
    const next = op(was);
    if (next === was) return;
    for (const [key, c] of this.#base) {
      const value = read(next, key);
      if (!same(c.value, value)) this.#base.set(key, { value, from: next });
    }
    // the structure given back is the one it made
    if (this.#shape && shapeOf(was) !== shapeOf(next)) this.#shape = { ...this.#shape, was: next };
    this.#touch();
  }

  /** What `h` claims forgotten, not given back (the layout it was on is replaced). */
  drop(h: Held): void {
    if (h.claims.size) this.#touch();
    h.claims.clear();
    h.moved = false;
    this.#sweep();
  }

  /** Every hold lets go of all it changed (a layout someone chose is written whole), the holds going on empty. */
  forget(): void {
    if (this.active) this.#taken++;
    this.#touch();
    for (const h of this.#holds) {
      h.claims.clear();
      h.moved = false;
    }
    this.#base.clear();
    this.#shape = undefined;
  }

  /** The claims now, to `recall`; undefined when nothing is held. */
  claimed(): HeldClaims | undefined {
    if (!this.active) return undefined;
    return {
      of: new Map(this.#holds.map((h) => [h, { claims: new Map(h.claims), moved: h.moved }])),
      base: new Map(this.#base),
      shape: this.#shape,
    };
  }

  /** The claims as they were (`claimed`), of the holds that still last; a hold begun since keeps its own. */
  recall(claims: HeldClaims | undefined): void {
    this.#touch();
    const since = new Map(this.#base);
    for (const h of this.#holds) {
      const was = claims?.of.get(h);
      if (!was) continue;
      h.moved = was.moved;
      h.claims.clear();
      for (const [key, c] of was.claims) h.claims.set(key, c);
    }
    this.#base.clear();
    for (const h of this.#holds) {
      for (const key of h.claims.keys()) this.#base.set(key, claims?.base.get(key) ?? since.get(key)!);
    }
    this.#shape = claims?.shape;
  }

  /** A whole layout from elsewhere (a restore, an undo) held as the one before it was: `l` is what the holds give back. */
  over(l: ShellLayout): ShellLayout {
    this.#touch();
    this.#shape = undefined;
    for (const h of this.#holds) h.moved = [...h.claims.keys()].some((k) => kindOf(k) === 'place');
    if (!this.#base.size) return l;
    const top = new Map<PartKey, Claim>();
    for (const key of this.#base.keys()) {
      top.set(key, this.#top(key)!);
      this.#base.set(key, { value: read(l, key), from: l });
    }
    const next = give(l, top, undefined);
    // a part the layout does not have is not held
    for (const [key, c] of top) if (!same(read(next, key), c.value)) this.#forget(key);
    const now = shapeOf(next);
    this.#shape = now !== shapeOf(l) ? { was: l, now } : undefined;
    this.#touch();
    return next;
  }
}

// ---------------------------------------------------------------------------------------------------------------------
// The parts of a layout

const Edges = ['left', 'right', 'bottom'] as const;

function read(l: ShellLayout, key: PartKey): unknown {
  const id = idOf(key);
  switch (kindOf(key)) {
    case 'rail':
      return l.rail;
    case 'place':
      return placeOf(l, id);
    case 'hidden':
      return findView(l, id) ? l.hidden.includes(id) : undefined;
    case 'active':
      return findGroup(l, id)?.group.active;
    case 'fold':
      return findGroup(l, id)?.group.fold?.by;
    case 'size':
      return (nodeOf(l, id) as GroupNode | undefined)?.size;
    case 'across':
      return findGroup(l, id)?.group.across;
    case 'mode':
      return bandOf(l, id)?.mode;
    case 'folded':
      return bandOf(l, id)?.folded;
    case 'rect':
      return findGroup(l, id)?.window?.rect;
  }
}

/** Where a view is: in which group, and where that is (a window, a band's edge, an edge container, the region). */
function placeOf(l: ShellLayout, ref: ViewRef): string | undefined {
  const at = findView(l, ref);
  if (!at) return undefined;
  const g = at.group;
  if (at.window) return `window ${g.id}`;
  if (isBand(g)) return `band ${g.edge}`;
  return `${layoutIndex(l).regionGroups.has(g.id) ? 'region' : (homeOf(l, g.id) ?? 'beside')} ${g.id}`;
}

function same(a: unknown, b: unknown): boolean {
  if (a === b) return true;
  if (typeof a !== 'object' || typeof b !== 'object' || !a || !b) return false;
  const r = a as Rect;
  const s = b as Rect;
  return r.x === s.x && r.y === s.y && r.width === s.width && r.height === s.height;
}

/** The parts that differ between two layouts. */
function changed(a: ShellLayout, b: ShellLayout): PartKey[] {
  if (a === b) return [];
  const keys = new Set<PartKey>(['rail:']);
  for (const l of [a, b]) {
    for (const ref of placedViews(l)) keys.add(`place:${ref}`).add(`hidden:${ref}`);
    for (const g of layoutIndex(l).groups.keys())
      keys.add(`active:${g}`).add(`fold:${g}`).add(`across:${g}`).add(`rect:${g}`);
    for (const n of layoutIndex(l).nodes.keys()) keys.add(`size:${n}`);
    for (const x of bandsOf(l)) keys.add(`mode:${x.views[0]}`).add(`folded:${x.views[0]}`);
  }
  return [...keys].filter((k) => !same(read(a, k), read(b, k)));
}

/** A layout's structure as text: which views are where, in which order; no size, fold or open view. */
function shapeOf(l: ShellLayout): string {
  const node = (n: LayoutNode): string => {
    if (n.kind === 'group') return `${n.id}${isBand(n) ? `@${n.edge}` : ''}[${n.views.join()}]`;
    if (n.kind === 'split') return `${n.dir}${n.grid ? '#' : ''}(${n.children.map(node).join()})`;
    if (n.kind === 'content') return 'content';
    return `main{${n.root ? node(n.root) : ''};${(n.bands ?? []).map(node).join()}}`;
  };
  return `${node(l.root)}|${l.windows
    .map((w) => node(w.group))
    .sort()
    .join()}`;
}

/** `next` with the folds it made over `l` the shell's own. */
function shellFolds(l: ShellLayout, next: ShellLayout): ShellLayout {
  let out = next;
  for (const [id, { group }] of layoutIndex(next).groups) {
    if (group.fold?.by === 'person' && findGroup(l, id)?.group.fold?.by !== 'person')
      out = setFold(out, id, { by: 'shell' });
  }
  return out;
}

// ---------------------------------------------------------------------------------------------------------------------
// Giving back

/** `l` with each part as given; `shape`, while the structure is as holds left it: the structure before them, whole. */
function give(l: ShellLayout, parts: ReadonlyMap<PartKey, Claim>, shape: Shape | undefined): ShellLayout {
  let next = l;
  if (shape && shapeOf(l) === shape.now) next = withStructure(shape.was, l);
  else for (const [key, c] of parts) if (kindOf(key) === 'place') next = putBack(next, idOf(key), c);
  const node = <N extends LayoutNode>(n: N): N => {
    if (n.kind !== 'group' && n.kind !== 'split') return n;
    const o: Record<string, unknown> = {};
    const take = (kind: Kind, id: string, to: string = kind) => {
      const c = parts.get(`${kind}:${id}`);
      if (c) o[to] = c.value;
    };
    // the node that takes the rest has no size
    if (n.size !== undefined || (n.kind === 'group' && isBand(n))) take('size', n.id);
    if (n.kind === 'group') {
      take('active', n.id);
      take('across', n.id);
      take('fold', n.id);
      if (o.fold) o.fold = { by: o.fold };
      if (isBand(n)) {
        take('mode', n.views[0]);
        take('folded', n.views[0]);
      }
    }
    for (const k in o) if (o[k] !== (n as unknown as Record<string, unknown>)[k]) return { ...n, ...o };
    return n;
  };
  const root = mapTree(next.root, node) ?? next.root;
  const windows = next.windows.map((w) => {
    const group = node(w.group);
    const rect = (parts.get(`rect:${group.id}`)?.value as Rect | undefined) ?? w.rect;
    return group === w.group && rect === w.rect ? w : { ...w, group, rect };
  });
  const rail = parts.get('rail:')?.value as boolean | undefined;
  return normalize({ ...next, root, windows, hidden: hiddenOf(next, parts), rail: rail ?? next.rail });
}

/** The hidden views with each as given, those hidden again in the order they had. */
function hiddenOf(l: ShellLayout, parts: ReadonlyMap<PartKey, Claim>): readonly ViewRef[] {
  const hidden = new Set(l.hidden);
  let order: readonly ViewRef[] = [];
  for (const [key, c] of parts) {
    if (kindOf(key) !== 'hidden') continue;
    const ref = idOf(key);
    if (!c.value) hidden.delete(ref);
    else if (!hidden.has(ref)) {
      hidden.add(ref);
      order = c.from.hidden;
    }
  }
  return [...order.filter((r) => hidden.has(r)), ...[...hidden].filter((r) => !order.includes(r))];
}

/** The structure of `was` with everything else as `l` has it: sizes, folds, open views, windows' rectangles. */
function withStructure(was: ShellLayout, l: ShellLayout): ShellLayout {
  const as = (n: LayoutNode): LayoutNode => {
    if (n.kind !== 'group' && n.kind !== 'split') return n;
    const now = nodeOf(l, n.id) ?? findGroup(l, n.id)?.group;
    if (!now || now.kind !== n.kind) return n;
    const size = n.size === undefined || now.size === undefined ? n.size : now.size;
    if (n.kind === 'split') return size === n.size ? n : { ...n, size };
    const { active, fold, across, mode, folded } = now as BandNode;
    return {
      ...n,
      size,
      active,
      fold,
      across,
      ...(isBand(n) && isBand(now as GroupNode) ? { mode, folded } : {}),
    } as GroupNode;
  };
  const hidden = new Set(l.hidden);
  const gone = was.hidden.filter((r) => !findView(l, r));
  return normalize({
    ...l,
    root: mapTree(was.root, as) ?? was.root,
    windows: was.windows.map((w) => {
      const now = findGroup(l, w.group.id)?.window;
      return { group: as(w.group) as GroupNode, rect: now?.rect ?? w.rect, z: now?.z ?? w.z };
    }),
    hidden: gone.length
      ? [
          ...was.hidden.filter((r) => gone.includes(r) || hidden.has(r)),
          ...l.hidden.filter((r) => !was.hidden.includes(r)),
        ]
      : l.hidden,
    seq: was.seq,
  });
}

/**
 * `ref` back where `claim` had it, the structure changed since: in its group when that is still there, else in a group
 * of its own beside what was next to it. Its group there keeps its open view and its fold.
 */
function putBack(l: ShellLayout, ref: ViewRef, claim: Claim): ShellLayout {
  if (placeOf(l, ref) === claim.value) return l;
  const at = findView(claim.from, ref);
  if (!at) return removeView(l, ref);
  const g = at.group;
  const there = findGroup(l, g.id);
  let next: ShellLayout;
  if (isBand(g)) next = moveView(l, ref, { kind: 'band', edge: g.edge, size: g.size }, there ? undefined : g.id);
  else if (there && !!there.window === !!at.window) {
    const before = g.views.slice(0, g.views.indexOf(ref));
    const index = there.group.views.filter((v) => v !== ref && before.includes(v)).length;
    next = moveView(l, ref, { kind: 'tab', group: g.id, index });
    next = withGroup(next, g.id, there.group);
  } else {
    const id = there ? undefined : g.id;
    if (at.window) next = moveView(l, ref, { kind: 'float', rect: at.window.rect }, id);
    else next = besideOld(l, ref, g, claim.from, id);
    const made = findView(next, ref)?.group;
    if (made && !at.window) next = withGroup(next, made.id, { ...g, active: made.active });
  }
  // a move shows what it moves
  return l.hidden.includes(ref) && !next.hidden.includes(ref)
    ? normalize({ ...next, hidden: [...next.hidden, ref] })
    : next;
}

/** A group with the open view, the fold and the length across of another. */
function withGroup(l: ShellLayout, id: string, as: GroupNode): ShellLayout {
  const { active, fold, across } = as;
  const root = mapTree(l.root, (n) => (n.kind === 'group' && n.id === id ? { ...n, active, fold, across } : n))!;
  const windows = l.windows.map((w) => (w.group.id === id ? { ...w, group: { ...w.group, active } } : w));
  return normalize({ ...l, root, windows });
}

/** `ref` in a new group (`id`) where `g` was in `from`: beside its nearest neighbour still there, its container made again. */
function besideOld(l: ShellLayout, ref: ViewRef, g: GroupNode, from: ShellLayout, id: string | undefined): ShellLayout {
  const { parents } = layoutIndex(from);
  const home = Edges.find((e) => homeOf(from, g.id) === e);
  if (home && !edgeOf(l, home)) {
    const size = (edgeOf(from, home) as GroupNode | undefined)?.size;
    return moveView(l, ref, { kind: 'edge', home, size }, id);
  }
  let n: LayoutNode = g;
  for (let up = parents.get(n.id); up; n = up, up = parents.get(n.id)) {
    if (up.kind !== 'split') continue;
    const { children, dir } = up as SplitNode;
    const i = children.findIndex((c) => c.id === n.id);
    for (let d = 1; d < children.length; d++) {
      for (const j of [i - d, i + d]) {
        const by = children[j];
        if (!by || !nodeOf(l, by.id)) continue;
        const after = j < i;
        const side: Side = dir === 'row' ? (after ? 'right' : 'left') : after ? 'bottom' : 'top';
        const next = moveView(l, ref, { kind: 'split', node: by.id, side, size: (n as GroupNode).size }, id);
        if (next !== l) return next;
      }
    }
    if (up.id !== n.id && containsLeaf(up, 'content')) break;
  }
  if (home) return moveView(l, ref, { kind: 'edge', home, size: (n as GroupNode).size }, id);
  const region = layoutIndex(from).regionGroups.has(g.id);
  return moveView(
    l,
    ref,
    region
      ? { kind: 'region', side: 'right', size: g.size }
      : { kind: 'split', node: 'main', side: 'right', size: g.size },
    id,
  );
}
