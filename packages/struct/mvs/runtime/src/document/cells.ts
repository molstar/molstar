/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { isTooMuchTogether } from '@molstar/model/model/structure';
import { type State, type StateObjectCell, StateTransform, StateTransformer, StateTree } from '@molstar/core/state';
import type { RuntimeContext } from '@molstar/core/task';
import { UUID } from '@molstar/core/util/uuid';
import type { Worth } from './identity.js';
import { type Branches, branchesOf, isAsSaid, isPicture, mergeBranches } from './params.js';
import { type SaidCell, shared } from './record.js';

// The cells of an app's document (`load.md §7`): what it says differently from its record is written, and nothing else.

type Ref = StateTransform.Ref;

/** The mark of a version whose params did not change but whose surroundings did: it is evaluated again. */
const Again = '~';
const again = (version: string) => (version.endsWith(Again) ? version.slice(0, -Again.length) : version + Again);

const sameRefs = (a: readonly string[] | undefined, b: readonly string[] | undefined) =>
  (a?.length ?? 0) === (b?.length ?? 0) && (a ?? []).every((x, i) => x === b![i]);

const Flags = ['isGhost', 'isLocked', 'isHidden', 'isCollapsed'] as const;
/** `now` with the flags `next` says otherwise than `last`; `now` itself without any. */
function flags(
  now: StateTransform.State,
  last: StateTransform.State | undefined,
  next: StateTransform.State | undefined,
): StateTransform.State {
  const out: StateTransform.State = { ...now };
  let changed = false;
  for (const k of Flags) {
    if (!!last?.[k] === !!next?.[k] || !!now[k] === !!next?.[k]) continue;
    out[k] = !!next?.[k];
    changed = true;
  }
  if (!sameRefs(last?.hiddenParts, next?.hiddenParts) && !sameRefs(now.hiddenParts, next?.hiddenParts)) {
    out.hiddenParts = next?.hiddenParts;
    changed = true;
  }
  return changed ? out : now;
}

type SaidCells = ReadonlyMap<Ref, SaidCell>;
/** What it is said to hang on: a decorator in between (a `transform` that comes or goes) is its parent's own affair. */
function saidParent(c: SaidCell, cells: SaidCells): Ref {
  let { parent } = c;
  for (
    let p = cells.get(parent);
    p && StateTransformer.get(p.transformer).definition.isDecorator;
    p = cells.get(parent)
  )
    parent = p.parent;
  return parent;
}

const saysSame = (a: SaidCell, b: SaidCell, last: SaidCells, next: SaidCells) =>
  a.version === b.version &&
  a.transformer === b.transformer &&
  saidParent(a, last) === saidParent(b, next) &&
  sameRefs(a.tags, b.tags) &&
  sameRefs(a.dependsOn, b.dependsOn) &&
  Flags.every((k) => !!a.state?.[k] === !!b.state?.[k]) &&
  sameRefs(a.state?.hiddenParts, b.state?.hiddenParts);

/**
 * Cells that failed in an update of a document: they wait until it says them differently, or a `retry`; what was left
 * out for the others of its load (`isTooMuchTogether`) does not. */
const Waiting = new WeakSet<StateObjectCell>();

export interface CellsOptions {
  readonly retry: boolean;
  /**
   * Cells to make again though the document says them as before. They go first, with what hangs on them: evaluated
   * where it stands, a download of the same address keeps what it has.
   */
  readonly again?: (cell: StateObjectCell) => boolean;
  readonly signal?: AbortSignal;
  /** `State.UpdateOptions.isPublished` of its updates. */
  readonly isPublished: boolean;
}

/** How much each node of the last load is worth keeping, by its id (`identity.ts`). */
export function worthOfNodes(
  tree: StateTree,
  owns: (ref: Ref) => boolean,
  cells: readonly SaidCell[],
  parentOf: ReadonlyMap<string, string>,
): (id: string) => Worth {
  const worth = new Map<string, Worth>();
  const nodeOf = new Map<Ref, string>();
  for (const c of cells) {
    nodeOf.set(c.ref, c.node);
    if (tree.transforms.has(c.ref)) worth.set(c.node, 1);
  }
  const holds = (ref: Ref) => {
    for (let id = nodeOf.get(ref); id && worth.get(id) !== 2; id = parentOf.get(id)) worth.set(id, 2);
  };
  StateTree.doPreOrder(tree, tree.root, undefined, (t) => {
    // (what the plugin itself hangs on a node, unseen, is nobody's)
    if (t.ref === StateTransform.RootRef || owns(t.ref) || t.state.isGhost) return;
    if (owns(t.parent)) holds(t.parent);
    for (const d of t.dependsOn ?? []) if (owns(d)) holds(d);
  });
  return (id) => worth.get(id) ?? 0;
}

/** One update of a document's cells: the state's tree with what the document says differently, in up to three parts. */
export class CellsUpdate {
  /** What is written: the document but for what a person removed and it says as before. */
  private readonly doc = new Map<Ref, StateTransform>();
  private readonly docChildren = new Map<Ref, Ref[]>();
  private readonly last: ReadonlyMap<Ref, SaidCell>;
  /** What this update evaluated: once, though it has parts. */
  private readonly evaluated = new Set<Ref>();
  /** What it says of each picture, by branch. */
  private readonly branches = new Map<Ref, Branches>();
  /** What it says now, in the tree's order. */
  readonly said: readonly SaidCell[];

  constructor(
    private readonly state: State,
    private readonly owns: (ref: Ref) => boolean,
    serialized: StateTree.Serialized,
    nodes: ReadonlyMap<Ref, string>,
    last: readonly SaidCell[] | undefined,
    /** Whether the record was written in this plugin: of another nothing is believed (`load.md §7`, Trust). */
    private readonly isOwn: boolean,
  ) {
    this.last = new Map((last ?? []).map((c) => [c.ref, c]));
    const next: SaidCell[] = [];
    const all = new Map<Ref, StateTransform>();
    for (const s of serialized.transforms) {
      if (s.ref === StateTransform.RootRef) continue;
      const t = StateTransform.fromJSON(s);
      all.set(t.ref, t);
      const before = this.last.get(t.ref);
      const branches = !isPicture(t)
        ? undefined
        : isOwn && before?.version === t.version && before.branches
          ? before.branches
          : branchesOf(t.params as Record<string, unknown>);
      if (branches) this.branches.set(t.ref, branches);
      next.push({
        ref: t.ref,
        node: nodes.get(t.ref) ?? '',
        parent: t.parent,
        transformer: t.transformer.id,
        version: t.version,
        ...(branches ? { branches } : {}),
        ...(s.state && Object.keys(s.state).length ? { state: s.state as StateTransform.State } : {}),
        ...(t.tags?.length ? { tags: t.tags } : {}),
        ...(t.dependsOn?.length ? { dependsOn: t.dependsOn } : {}),
      });
    }
    this.said = shared(last, next, (c) => c.ref);
    const away = this.keptAway();
    for (const [ref, t] of all) {
      if (away.has(ref)) continue;
      this.doc.set(ref, t);
      const siblings = this.docChildren.get(t.parent);
      if (siblings) siblings.push(ref);
      else this.docChildren.set(t.parent, [ref]);
    }
  }

  /**
   * What somebody removed and the document says as before: it stays away. What one removal took is one thing, a node
   * with what hung on it and what depended on it; anything of it said differently, or something new on it, brings all
   * of it back.
   */
  private keptAway(): Set<Ref> {
    const { transforms } = this.state.tree;
    const next = new Map(this.said.map((c) => [c.ref, c]));
    const gone = new Map<Ref, Ref>();
    for (const ref of this.last.keys()) if (!transforms.has(ref)) gone.set(ref, ref);
    if (!gone.size) return new Set();
    const groupOf = (ref: Ref): Ref => {
      let at = ref;
      while (gone.get(at) !== at) at = gone.get(at)!;
      gone.set(ref, at);
      return at;
    };
    const around = (c: SaidCell) => [c.parent, ...(c.dependsOn ?? [])].filter((r) => gone.has(r));
    for (const ref of gone.keys()) for (const r of around(this.last.get(ref)!)) gone.set(groupOf(r), groupOf(ref));
    const back = new Set<Ref>();
    for (const ref of gone.keys()) {
      const c = next.get(ref);
      if (!c || !saysSame(this.last.get(ref)!, c, this.last, next)) back.add(groupOf(ref));
    }
    for (const c of this.said) {
      const l = this.last.get(c.ref);
      if (!l || !saysSame(l, c, this.last, next)) for (const r of around(c)) back.add(groupOf(r));
    }
    return new Set([...gone.keys()].filter((ref) => next.has(ref) && !back.has(groupOf(ref))));
  }

  /**
   * The parts: new files are read while the last picture stands; what is new or changed is made beside what goes; then
   * that goes, and `records` are written (each a transform, or a ref that goes). So there is no moment without a
   * picture. Returns whether anything changed.
   */
  async run(
    ctx: RuntimeContext,
    options: CellsOptions,
    records: () => ReadonlyMap<Ref, StateTransform | undefined>,
  ): Promise<boolean> {
    let changed = false;
    const how = { ...UpdateOptions, isPublished: options.isPublished };
    const stale = [...this.state.cells].filter(
      ([ref, c]) => this.doc.has(ref) && c.status === 'ok' && options.again?.(c),
    );
    if (stale.length) {
      const tree = this.state.tree.asTransient();
      for (const [ref] of stale) if (tree.transforms.has(ref)) tree.remove(ref);
      await this.state.updateTree(tree.asImmutable(), how).runInContext(ctx);
      changed = true;
    }
    let leaving = false;
    for (const ref of this.state.cells.keys())
      if (this.owns(ref) && !this.doc.has(ref)) {
        leaving = true;
        break;
      }
    const arriving = [...this.doc.keys()].some((ref) => !this.state.tree.transforms.has(ref));
    const inTwo = leaving && arriving;
    const parts = [
      ...(inTwo ? [() => this.withSources(), () => this.merged(true, options)] : []),
      () => this.withRecords(this.merged(false, options), records()),
    ];
    for (const part of parts) {
      options.signal?.throwIfAborted();
      const tree = part();
      if (!tree || isSameTree(this.state.tree, tree)) continue;
      changed = true;
      await this.state.updateTree(tree, how).runInContext(ctx);
    }
    options.signal?.throwIfAborted();
    return changed;
  }

  /** Whether what `cell` evaluates now is the document's (`load.md §7`, Trust). */
  says(cell: StateObjectCell): boolean {
    const t = this.doc.get(cell.transform.ref);
    return !!t && isAsSaid(cell, t, true);
  }

  /** The document's cells that fail now, and whether each did before this update; they wait from now on. */
  failed(): { ref: Ref; message: string; isNew: boolean }[] {
    const out: { ref: Ref; message: string; isNew: boolean }[] = [];
    for (const [ref, cell] of this.state.cells) {
      if (!this.owns(ref)) continue;
      if (cell.status !== 'error') Waiting.delete(cell);
      // (what is below a cell that failed has no reason of its own)
      else if (cell.errorText) {
        out.push({ ref, message: cell.errorText, isNew: !Waiting.has(cell) || this.evaluated.has(ref) });
        Waiting.add(cell);
      }
    }
    return out;
  }

  /** The state's tree with the document's new files read and not yet drawn; undefined without any. */
  private withSources(): StateTree | undefined {
    const tree = this.state.tree.asTransient();
    let added = false;
    const add = (ref: Ref) => {
      const t = this.doc.get(ref)!;
      if (isPicture(t) || t.dependsOn?.some((d) => !tree.transforms.has(d))) return;
      tree.add(t);
      this.evaluated.add(ref);
      added = true;
      for (const c of this.docChildren.get(ref) ?? []) add(c);
    };
    for (const ref of this.docChildren.get(StateTransform.RootRef) ?? []) if (!tree.transforms.has(ref)) add(ref);
    return added ? tree.asImmutable() : undefined;
  }

  /**
   * The document's nodes, then under them what others put there. `keepLeaving`: what the document no longer has stays
   * too, but for its decorators (they would act on the new nodes).
   */
  private merged(keepLeaving: boolean, options: CellsOptions): StateTree {
    const old = this.state.tree;
    const nodes = new Map<Ref, StateTransform>([[StateTransform.RootRef, old.root]]);
    const children = new Map<Ref, Ref[]>([[StateTransform.RootRef, []]]);
    const isDecorator = (ref: Ref) => !!nodes.get(ref)?.transformer.definition.isDecorator;
    const put = (t: StateTransform) => {
      nodes.set(t.ref, t);
      children.set(t.ref, []);
    };
    for (const t of this.doc.values()) {
      put(t);
      children.get(t.parent)!.push(t.ref);
    }

    const gone = new Set<Ref>();
    StateTree.doPreOrder(old, old.root, undefined, (t) => {
      if (t.ref === StateTransform.RootRef || this.doc.has(t.ref)) return;
      const own = this.owns(t.ref);
      const { isDecorator: decorates } = t.transformer.definition;
      if (own && (!keepLeaving || decorates)) {
        gone.add(t.ref);
        return;
      }
      // below a decorator that goes, what it decorated is the parent
      let parent = t.parent;
      while (gone.has(parent) && old.transforms.get(parent).transformer.definition.isDecorator) {
        parent = old.transforms.get(parent).parent;
      }
      // (what depends on a cell that is gone goes with it, as `TransientTree.remove` does)
      if (!nodes.has(parent) || t.dependsOn?.some((d) => !nodes.has(d) && (gone.has(d) || !old.transforms.has(d)))) {
        gone.add(t.ref);
        return;
      }
      put(t);
      if (decorates) {
        // as `StateBuilder.insert`: it takes over the children
        children.set(t.ref, children.get(parent)!);
        children.set(parent, [t.ref]);
      } else {
        // as `StateBuilder.apply`: below the decorators
        for (let c = children.get(parent)!; c.length === 1 && isDecorator(c[0]); c = children.get(parent)!)
          parent = c[0];
        children.get(parent)!.push(t.ref);
      }
    });
    // a dependency later in the tree than its dependent may have gone after it
    for (let more = true; more; ) {
      more = false;
      for (const t of [...nodes.values()]) {
        if (this.doc.has(t.ref) || !nodes.has(t.ref) || !t.dependsOn?.some((d) => !nodes.has(d))) continue;
        const drop = (ref: Ref) => {
          for (const c of children.get(ref)!) drop(c);
          nodes.delete(ref);
          children.delete(ref);
        };
        drop(t.ref);
        more = true;
      }
    }

    const tree = StateTree.createEmpty(old.root).asTransient();
    const hidden = new Set<Ref>();
    const add = (ref: Ref, parent: Ref) => {
      if (!nodes.has(ref)) return;
      const t = this.written(nodes.get(ref)!, parent, options);
      // what is new in a node somebody hid is hidden with it
      const isIn = !old.transforms.has(ref) && hidden.has(parent);
      tree.add(isIn && !t.state.isHidden ? { ...t, state: { ...t.state, isHidden: true } } : t);
      if (isIn || (t.state.isHidden && !this.doc.get(ref)?.state.isHidden)) hidden.add(ref);
      for (const c of children.get(ref)!) add(c, ref);
    };
    for (const c of children.get(StateTransform.RootRef)!) add(c, StateTransform.RootRef);
    return tree.asImmutable();
  }

  private withRecords(tree: StateTree, records: ReadonlyMap<Ref, StateTransform | undefined>): StateTree {
    const out = tree.asTransient();
    for (const [ref, t] of records) {
      const now = out.transforms.has(ref) ? out.transforms.get(ref) : undefined;
      if (now === t) continue;
      if (now) out.remove(ref);
      if (t) out.add(t);
    }
    return out.asImmutable();
  }

  /** The transform of `t` under `parent`: the state's own object where nothing about it is written. */
  private written(t: StateTransform, parent: Ref, { retry, again: isAgain }: CellsOptions): StateTransform {
    const { tree, cells } = this.state;
    const old = tree.transforms.has(t.ref) ? tree.transforms.get(t.ref) : undefined;
    if (!old) {
      this.evaluated.add(t.ref);
      return t.parent === parent ? t : { ...t, parent };
    }
    const moved = old.parent !== parent;
    if (!this.doc.has(t.ref)) return moved ? { ...old, parent, version: again(old.version) } : old;

    const last = this.last.get(t.ref);
    const cell = cells.get(t.ref);
    const isNew = !this.evaluated.has(t.ref);
    // (none said before: made in this update's first part, so as it is to be, or by a document whose record is lost)
    const state = flags(old.state, last ? last.state : isNew ? old.state : t.state, t.state);
    // (the tags too: a `ref` is on a structure, or on its `transform` once it has one)
    let tags = !last || !sameRefs(last.tags, t.tags) ? t.tags : old.tags;
    let dependsOn = !last || !sameRefs(last.dependsOn, t.dependsOn) ? t.dependsOn : old.dependsOn;
    let params =
      isNew &&
      old.version !== t.version &&
      (!last || last.version !== t.version || last.transformer !== t.transformer.id);
    if (!this.isOwn && isNew) {
      const asSaid = !!cell && isAsSaid(cell, t, false);
      if (!asSaid && !(isPicture(t) && old.transformer === t.transformer)) {
        this.evaluated.add(t.ref);
        const version = old.version === t.version ? again(t.version) : t.version;
        return { ...t, parent, state, version };
      }
      if (asSaid) params = false;
      ({ tags, dependsOn } = t);
    }
    if (params) {
      this.evaluated.add(t.ref);
      // what somebody did to a picture stays, but for what is said differently of it
      const isTouched = last && old.version !== last.version && old.version !== again(last.version);
      if (!isTouched || !last.branches || old.transformer !== t.transformer)
        return { ...t, parent, tags, dependsOn, state };
      const merged = mergeBranches(
        old.params as Record<string, unknown>,
        t.params as Record<string, unknown>,
        last.branches,
        this.branches.get(t.ref)!,
      );
      return { ...t, params: merged, version: UUID.create22(), parent, tags, dependsOn, state };
    }
    const evaluate =
      moved ||
      !sameRefs(old.dependsOn, dependsOn) ||
      !sameRefs(old.tags, tags) ||
      // one that failed in an update waits; what failed otherwise (an undo's read, a session's) is tried again
      (isNew &&
        cell?.status === 'error' &&
        !!cell.errorText &&
        (retry || !Waiting.has(cell) || isTooMuchTogether(cell.errorText) || !!isAgain?.(cell)));
    if (evaluate) this.evaluated.add(t.ref);
    if (!evaluate && state === old.state) return old;
    return { ...old, parent, state, tags, dependsOn, version: evaluate ? again(old.version) : old.version };
  }
}

export const UpdateOptions = { doNotLogTiming: true, keepErrors: true } as const;

/** The same transforms (each holds its parent); the order of siblings aside. */
function isSameTree(a: StateTree, b: StateTree): boolean {
  if (a.transforms.size !== b.transforms.size) return false;
  let same = true;
  StateTree.doPreOrder(b, b.root, undefined, (t) => {
    if (t.ref !== StateTransform.RootRef && (!a.transforms.has(t.ref) || a.transforms.get(t.ref) !== t)) same = false;
    return same;
  });
  return same;
}
