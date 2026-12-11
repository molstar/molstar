/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Link integrity through uses (_spec/patches.md "Patches", Link integrity): the refs that name a node of an instance
// (an id path past a use, an exposed step, a use's override address, a relative ref in its overrides) are held with the
// def's referrers, the uses in the ref index, so an edit of a def reaches them through its uses, transitively, never by
// a walk of the tree.
//
// - A rename or a move inside a body rewrites them in the same patch, op by op: each is read level by level in the
//   instance before the move (schema/trace.ts) and found again after it by where its anchors are written; a relative
//   one in a use's overrides read from the node its op wrote before, printed from the one it writes after.
// - At the end they are judged, the old root against the new: a ref through a use, or an exposed step, that named a
//   node (on the surface or off it) and names none is dangling; one off the surface now `repr.schema.def.surface`; one
//   that names another node, by lineage, rebound. An override address that named a node and names none (its node
//   removed, its exposed name gone) is dangling, one naming another node rebound; one an op wrote must name one. A def
//   resolver's addresses count as naming (ref-pass.ts).
// - The uses an edit of a def reaches, transitively, are the ones re-validated (schema/revalidate.ts); an override
//   address whose exposed name is gone is left to integrity's dangling.

import { arrayEqual } from '../../util/array.js';
import type { Changes, DefinitionsSpec, Language } from '../schema/index.js';
import { readIdOps, type IdOp } from '../schema/ops.js';
import { type OverrideTarget, Skeletons, type SkeletonNode } from '../schema/skeleton.js';
import { defAbove, heldUses } from '../schema/definitions.js';
import { exposedNames, firstUse, followIn, inBody, traceIds, traceIn, type Traced } from '../schema/trace.js';
import { transitiveUses } from '../schema/uses.js';
import {
  type Address,
  type AddressPattern,
  address,
  isAddressAtom,
  isNode,
  type Issue,
  issueOf,
  type Node,
  own,
  parseAddress,
  printPattern,
  resolveAddress,
  type TreePath,
  type Value,
} from '../tree/index.js';
import { SchemaIssues } from '../schema/issues.js';
import { valueAtPath } from '../tree/path.js';
import type { ApplyOptions, Op } from './patch.js';
import { sameAddress } from './paths.js';
import type { LiveRefs, LiveSite } from './ref-index.js';
import { moved, type RefValue, refText, runsAt } from './refs.js';
import { type Draft, siteKeyOf, type Work } from './work.js';

/** How a judged ref is reported: link integrity's report (dangling, rebound) and its issues (an off-surface ref). */
export interface DefReport {
  readonly report: (code: 'repr.patch.dangling' | 'repr.patch.rebound', message: string, s: LiveSite) => void;
  readonly issues: Issue[];
  readonly stepPath: (d: Draft) => TreePath;
}

/** A use held at an address: the node holding it (itself, or a node with it in a slot) and where in it. */
interface Held {
  readonly host: Address;
  readonly rel: TreePath;
  readonly use: Node;
}

/** A ref's pattern (an atom's, or a string's read relative too), or undefined. */
function patternOf(v: RefValue): AddressPattern | undefined {
  return isAddressAtom(v) ? v.pattern : parseAddress(v, { relative: true }).pattern;
}

/** The name of an exposed step right after a pattern's leading ids, or undefined. */
function exposedAfter(d: DefinitionsSpec, p: AddressPattern | undefined): string | undefined {
  if (!p) return undefined;
  const s = p.segments.find((x) => typeof x !== 'string');
  if (!s || typeof s === 'string' || s.kind !== d.exposed) return undefined;
  const a = s.args;
  return a?.length === 1 && typeof a[0] === 'string' ? a[0] : a?.length === 1 ? String(a[0]) : undefined;
}

const keyIds = (k: string): Address => (k.length > 1 ? k.slice(1).split('/') : []);

/** An override address's ids from the instance's root (`./a/b`), or undefined (an exposed step, any other form). */
function idsOf(p: AddressPattern | undefined): Address | undefined {
  return p && p.up === 0 && p.segments.every((x) => typeof x === 'string') ? (p.segments as Address) : undefined;
}

/** A use's overrides after a move rewrote them: its instance, and the ids each op writes at, before and after. */
interface Rewritten {
  readonly inst?: SkeletonNode;
  readonly written: ReadonlyMap<number, { readonly before: Address; readonly after: Address }>;
}

export class DefRefs {
  readonly d: DefinitionsSpec;
  private affectedUses?: { readonly now: Address; readonly was?: Address }[];
  private findings?: SetFinding[];
  private readonly sks = new WeakMap<Node, Skeletons>();

  constructor(
    readonly work: Work,
    readonly live: LiveRefs,
    readonly language: Language,
    readonly options: ApplyOptions,
  ) {
    this.d = language.definitions!;
  }

  /** A root's skeletons, one a root an apply (the judge and the filter of re-validation share them). */
  private skeletons(root: Node): Skeletons {
    let sk = this.sks.get(root);
    if (!sk) this.sks.set(root, (sk = new Skeletons(this.language, this.d, root, this.options.validate?.resolve)));
    return sk;
  }

  /** Whether a move op takes a node inside a def's body (below its body root): what refs through uses may name. */
  bodyMove(op: Op): boolean {
    if (op.op !== 'move' || !Array.isArray(op.at)) return false;
    let dr: Draft | undefined = this.work.root.draft;
    // with `child`, `at` is the moved node's parent
    const parent = op.child !== undefined ? op.at.length : op.at.length - 1;
    for (let i = 0; i < parent - 1; i++) {
      dr = this.work.kid(dr, op.at[i]);
      if (!dr) return false;
      if (dr.kind === this.d.def) return true;
    }
    return false;
  }

  /** The uses that name `def` (the ref index's referrers): a use by its address, a use in a slot by its holder's. */
  referrers = (def: Address): Address[] => {
    const out: Address[] = [];
    const seen = new Set<string>();
    for (const s of this.live.under(def)) {
      const r = s.rel;
      if (s.run.length !== def.length || r[r.length - 2] !== 'params' || r[r.length - 1] !== this.d.keys.def) continue;
      const holder = r.length === 2 ? s.holder : valueAtPath({ params: s.holder.params }, r.slice(0, -2));
      const kind = r.length === 2 ? s.holder.kind : isNode(holder as Value) ? (holder as Node).kind : undefined;
      if (kind !== this.d.use) continue;
      const at = this.work.addressOf(s.holder);
      if (!at) continue;
      const k = at.join('/');
      if (!seen.has(k)) seen.add(k), out.push(at);
    }
    return out;
  };

  /**
   * After a move inside a body (`from` to `to`, `before` and `after` the tree around it): every override address and
   * ref through a use that named what moved, through the def's uses transitively, rewritten to name it where it is.
   */
  rewrite(before: Node, after: Node, from: Address, to: Address) {
    const D = defAbove(this.d, before, from)?.at;
    if (!D || from.length < D.length + 2) return;
    const back = (a: Address) => moved(a, to, from);
    const uses = transitiveUses(this.language, before, D, (def) => this.referrers(moved(def, from, to)).map(back));
    if (!uses.length) return;
    const skB = this.skeletons(before);
    const skA = this.skeletons(after);
    const map = (k: string) => (k[0] === 'T' ? `T${moved(keyIds(k), from, to).join('/')}` : k);
    for (const ub of uses) {
      const ua = moved(ub, from, to);
      const hostB = resolveAddress(before, ub);
      const hostA = resolveAddress(after, ua);
      const draft = this.work.find(ua);
      if (!hostB || !hostA || !draft) continue;
      const heldB = heldUses(this.d, hostB);
      let own: Rewritten | undefined;
      for (const h of heldUses(this.d, hostA)) {
        const b = heldB.find((x) => arrayEqual(x.rel, h.rel));
        const r = b && this.rewriteSet(skB, skA, { host: ub, rel: b.rel, use: b.use }, { host: ua, ...h }, draft, map);
        if (!h.rel.length) own = r;
      }
      // the refs through the use read in its instance with its overrides as rewritten, and the relative refs in them
      if (hostA.kind === this.d.use) this.rewriteThrough(skB, skA, before, after, ub, ua, map, from, to, own);
    }
  }

  /**
   * A use's override addresses, op by op over both instances: each read before and found again after. Its instance
   * after the move, its overrides as rewritten (undefined when it has none), and the ids each op writes at, before and
   * after (the holder of a relative ref in its value or node).
   */
  private rewriteSet(
    skB: Skeletons,
    skA: Skeletons,
    b: Held,
    a: Held,
    draft: Draft,
    map: (k: string) => string | undefined,
  ): Rewritten | undefined {
    const k = this.d.keys.set;
    const setB = b.use.params ? own(b.use.params, k) : undefined;
    const setA = a.use.params ? own(a.use.params, k) : undefined;
    let stB = skB.bare(b.use, b.rel.length ? undefined : b.host, inBody(this.d, skB.root!, b.host));
    let stA = skA.bare(a.use, a.rel.length ? undefined : a.host, inBody(this.d, skA.root!, a.host));
    if (typeof stB === 'string' || typeof stA === 'string' || stB.unresolved || stA.unresolved) return undefined;
    const written = new Map<number, { readonly before: Address; readonly after: Address }>();
    if (!isNode(setB) || !isNode(setA)) return { inst: stA, written };
    const opsB = readIdOps(setB);
    const opsA = readIdOps(setA);
    const depth = { value: 0 };
    for (const oA of opsA) {
      const oB = opsB.find((x) => x.index === oA.index);
      if (!oB) continue;
      const fresh: Partial<Record<'at' | 'parent', OverrideTarget>> = {};
      const writes = oB.op === 'insert' ? 'parent' : 'at';
      const idsB = idsOf(oB[writes]);
      if (idsB) written.set(oA.index, { before: idsB, after: idsB });
      for (const key of ['at', 'parent'] as const) {
        const p = oB[key];
        if (!p || p.up !== 0) continue;
        const last = p.segments[p.segments.length - 1];
        const step = last !== undefined && typeof last !== 'string' ? [last] : [];
        const ids = p.segments.slice(0, p.segments.length - step.length);
        if (ids.some((x) => typeof x !== 'string')) continue;
        const tr = traceIn(skB, stB, ids as Address);
        if (tr.kind === 'none') continue;
        const next = followIn(skA, stA, ids as Address, tr.levels, map);
        if (!next || sameAddress(next, ids as Address)) continue;
        if (key === writes && idsB && !step.length) written.set(oA.index, { before: idsB, after: next });
        const pattern: AddressPattern = { up: 0, segments: [...next, ...step], subtree: false };
        fresh[key] = step.length ? skA.target(stA, pattern) : { path: next };
        const old = own(setA.children![oA.index].params ?? {}, key);
        const text = printPattern(pattern);
        const value = isAddressAtom(old) ? address(text) : text;
        this.live.rewriteSite(draft, [...a.rel, 'params', k, 'children', oA.index, 'params', key], value);
      }
      const nb = skB.overrideOp(stB, oB, depth);
      if (typeof nb === 'string') return { written };
      if (nb) stB = nb;
      const na = skA.overrideOp(stA, oA, depth, undefined, (o, key, state) => fresh[key] ?? skA.target(state, o[key]!));
      if (typeof na === 'string') return { written };
      if (na) stA = na;
    }
    return { inst: stA, written };
  }

  /**
   * The refs through a use (ids past it), and the relative refs in its overrides (from the node their op writes): each
   * read before the move and found again after it.
   */
  private rewriteThrough(
    skB: Skeletons,
    skA: Skeletons,
    before: Node,
    after: Node,
    ub: Address,
    ua: Address,
    map: (k: string) => string | undefined,
    from: Address,
    to: Address,
    own?: Rewritten,
  ) {
    let instA = own?.inst;
    // the relative refs in its overrides whose op's address a move rewrote may name outside it from there: read too
    const draft = own?.written.size ? this.work.find(ua) : undefined;
    const sites = new Set(this.live.under(ua));
    if (draft)
      for (const s of this.live.overlayOf(draft, siteKeyOf('params', this.d.keys.set))) if (s.step) sites.add(s);
    for (const s of sites) {
      if (s.run.length <= ua.length && !s.step) continue;
      let runB: Address | undefined;
      let holder: Address | undefined;
      if (s.step) {
        // a relative ref in the use's own overrides: its holder before is the node its op wrote then
        const h = s.step.override ? s.step.holder : undefined;
        const w = h && own?.written.get(s.step.op);
        if (!h || !w) continue;
        holder = h;
        const base = h.slice(ua.length + w.after.length);
        runB = runsAt(s.value, [...ub, ...w.before, ...base])?.[0];
        if (!runB) continue;
      } else {
        runB = moved(s.run, to, from);
        holder = this.work.addressOf(s.holder);
      }
      const tB = traceIds(skB, before, runB);
      if ((tB.kind !== 'instance' && tB.kind !== 'surface') || tB.levels.length < 2) continue;
      if (!instA) {
        const p = skA.place(resolveAddress(after, ua)!, ua, inBody(this.d, after, ua));
        if (typeof p === 'string' || p.unresolved) return;
        instA = p;
      }
      const rest = followIn(skA, instA, runB, tB.levels.slice(1), map);
      if (!rest) continue;
      const ids = [...ua, ...rest];
      if (sameAddress(ids, s.run)) continue;
      const v = withRun(s.value, ids, holder);
      if (v !== undefined) this.live.rewriteSite(s.holder, s.rel, v);
    }
  }

  /**
   * The defs an apply changed (a node made, removed, moved, its params or children changed, at a def or inside one)
   * and the uses that reach them, transitively, with the uses whose own keys changed and those made: by their
   * addresses now and, for the old root's, then.
   */
  affected(after: Node, changes: Changes): readonly { readonly now: Address; readonly was?: Address }[] {
    if (this.affectedUses) return this.affectedUses;
    const defs = new Map<string, Address>();
    const add = (root: Node, a: Address, old: boolean) => {
      const D = defAbove(this.d, root, a, true)?.at;
      if (!D) return;
      const now = old ? this.forward(D) : D;
      if (now && resolveAddress(after, now)?.kind === this.d.def) defs.set(now.join('/'), now);
    };
    for (const a of changes.made) add(after, a, false);
    for (const p of changes.params) add(after, p.at, false);
    for (const a of changes.children) add(after, a, false);
    for (const m of changes.moved) add(after, m.to, false), add(this.work.old, m.from, true);
    for (const a of changes.removed) add(this.work.old, a, true);
    const uses = new Map<string, Address>();
    for (const D of defs.values())
      for (const u of transitiveUses(this.language, after, D, this.referrers)) uses.set(u.join('/'), u);
    for (const p of changes.params) {
      const n = resolveAddress(after, p.at);
      if (heldUses(this.d, n).length) uses.set(p.at.join('/'), p.at);
    }
    // the uses a patch made, at any depth of what it made
    for (const a of changes.made) {
      const go = (n: Node, at: Address) => {
        if (heldUses(this.d, n).length) uses.set(at.join('/'), at);
        for (const c of n.children ?? []) if (c.id !== undefined) go(c, [...at, c.id]);
      };
      const n = resolveAddress(after, a);
      if (n) go(n, a);
    }
    this.affectedUses = [...uses.values()].map((now) => {
      const was = this.work.originAt(now);
      return was ? { now, was } : { now };
    });
    return this.affectedUses;
  }

  /** The defs whose parameters the apply changed: their bodies' holes are checked again (now and in the old root). */
  reparameterized(after: Node, changes: Changes): { readonly now: Address; readonly was?: Address }[] {
    const out: { now: Address; was?: Address }[] = [];
    for (const p of changes.params) {
      if (p.where !== 'params' || !p.keys.includes(this.d.keys.parameters)) continue;
      if (resolveAddress(after, p.at)?.kind !== this.d.def) continue;
      const was = this.work.originAt(p.at);
      out.push(was ? { now: p.at, was } : { now: p.at });
    }
    return out;
  }

  /** An old root's address where the moves put it (undefined: it was removed). */
  private forward(a: Address): Address | undefined {
    let x = a;
    for (const m of this.work.moves) x = moved(x, m.from, m.to);
    return resolveAddress(this.work.old, a) && this.work.find(x) ? x : undefined;
  }

  /** Whether link integrity leaves a ref to this pass: its id run passes a use (in either root), or an exposed step follows it. */
  claims(s: LiveSite, after: Node): boolean {
    if (exposedAfter(this.d, patternOf(s.value)) !== undefined) return true;
    if (firstUse(this.d, after, s.run) >= 0) return true;
    const old = s.holder.made ? undefined : this.live.runBefore(s);
    return !!old && firstUse(this.d, this.work.old, old) >= 0;
  }

  /**
   * Judges the refs through uses (_spec/patches.md "Patches", Link integrity), the old root against the new: those link
   * integrity left here (`claimed`), the refs through and the exposed steps past each affected use, and each affected
   * use's override addresses.
   */
  judge(after: Node, changes: Changes, claimed: readonly LiveSite[], out: DefReport) {
    const skO = this.skeletons(this.work.old);
    const skN = this.skeletons(after);
    const seen = new Map<Draft, Set<string>>();
    const once = (s: LiveSite) => {
      let set = seen.get(s.holder);
      if (!set) seen.set(s.holder, (set = new Set()));
      const k = s.rel.join('\u0000');
      if (set.has(k)) return false;
      set.add(k);
      return true;
    };
    for (const s of claimed) if (once(s)) this.judgeSite(s, skO, skN, after, out);
    for (const u of this.affected(after, changes)) {
      for (const s of this.live.under(u.now)) {
        const through = s.run.length > u.now.length;
        const exposed = sameAddress(s.run, u.now) && exposedAfter(this.d, patternOf(s.value)) !== undefined;
        if ((through || exposed) && once(s)) this.judgeSite(s, skO, skN, after, out);
      }
    }
    for (const f of this.setFindings(after, changes, skO, skN)) out.report(f.code, f.message, f.site);
  }

  /** What a ref names now or then: a node (written, or on an instance's surface), one off the surface, or none. */
  private status(sk: Skeletons, root: Node, run: Address, name: string | undefined): 'named' | 'surface' | 'none' {
    if (name !== undefined) return exposedNames(sk, root, run, name) ? 'named' : 'none';
    const t = traceIds(sk, root, run);
    if (t.kind === 'written' || t.kind === 'instance') return 'named';
    if (t.kind === 'surface') return 'surface';
    return this.options.validate?.resolve?.(run) ? 'named' : 'none';
  }

  private judgeSite(s: LiveSite, skO: Skeletons, skN: Skeletons, after: Node, out: DefReport) {
    const h = s.holder;
    const name = exposedAfter(this.d, patternOf(s.value));
    const now = this.status(skN, after, s.run, name);
    const surface = () =>
      out.issues.push(
        issueOf(SchemaIssues, 'repr.schema.def.surface', "The ref names a node off its use's surface", {
          path: [...out.stepPath(h), ...s.rel],
          ...(this.work.addressOf(h) ? { address: `/${this.work.addressOf(h)!.join('/')}` } : {}),
        }),
      );
    if (h.made || h.written?.has(siteKeyOf(s.rel[0] as 'params', s.rel[1]))) {
      if (now === 'none') out.report('repr.patch.dangling', 'The ref names no node', s);
      else if (now === 'surface') surface();
      return;
    }
    const old = valueAtPath(h.origin, s.rel);
    const runO = s.step?.override
      ? this.overrideRunBefore(s, old)
      : old === s.value
        ? this.live.runBefore(s)
        : typeof old === 'string' || isAddressAtom(old)
          ? this.live.runOf(old, h.origin, h.oldAddress, s.rel)
          : undefined;
    const nameO = old === s.value ? name : exposedAfter(this.d, patternOf(old as RefValue));
    const was = runO ? this.status(skO, this.work.old, runO, nameO) : 'none';
    // one off the surface was a node too: gone, it dangles; named now (a new exposure), it is the same node or rebound
    if (was !== 'none' && now === 'none') out.report('repr.patch.dangling', 'The ref names no node', s);
    else if (was === 'named' && now === 'surface') surface();
    else if (was === 'none' && now === 'named')
      out.report('repr.patch.rebound', 'A ref that named no node names one now', s);
    else if (was !== 'none' && now === 'named' && runO) {
      const tO = traceIds(skO, this.work.old, runO);
      const tN = traceIds(skN, after, s.run);
      if (!this.same(tO, runO, tN, s.run))
        out.report('repr.patch.rebound', 'The node the ref named is gone, and its address names another', s);
    }
  }

  /** Whether two traces name the same node: each level's anchor by lineage (the new root's keys mapped to the old's). */
  private same(a: Traced, aIds: Address, b: Traced, bIds: Address): boolean {
    if (a.kind === 'none' || b.kind === 'none') return true; // a resolver's def: no lineage to compare
    if (a.levels.length !== b.levels.length) return false;
    for (let l = 0; l < a.levels.length; l++) {
      const x = a.levels[l];
      const y = b.levels[l];
      if ((x.key === undefined) !== (y.key === undefined)) return false;
      if (x.key !== undefined && x.key !== this.toOld(y.key!)) return false;
      // the ids after its anchor (its whole run when it has none): what an override inserted
      const xs = aIds.slice(Math.max(x.anchor + 1, x.from), x.to);
      const ys = bIds.slice(Math.max(y.anchor + 1, y.from), y.to);
      if (xs.length !== ys.length || xs.some((v, i) => v !== ys[i])) return false;
    }
    return true;
  }

  /**
   * A relative ref in a use's own overrides, in the old root: its run from the node its op wrote there (the use's old
   * address, the op's ids then, the embedded node's ids below), or undefined (a use the patch made, an op with none).
   */
  private overrideRunBefore(s: LiveSite, old: Value | undefined): Address | undefined {
    const h = s.holder;
    const st = s.step!;
    const at = this.work.addressOf(h);
    if (h.made || !h.oldAddress || !at || !st.holder || !(typeof old === 'string' || isAddressAtom(old)))
      return undefined;
    const ids = (container: Value) => {
      const op = valueAtPath(container, [...st.rel, 'children', st.op]);
      if (!isNode(op)) return undefined;
      return idsOf(
        patternOf((op.params ? own(op.params, op.kind === 'insert' ? 'parent' : 'at') : undefined) as RefValue),
      );
    };
    const now = ids({ params: h.params ?? {} } as Node);
    const then = ids(h.origin as Node);
    if (!now || !then) return undefined;
    return runsAt(old, [...h.oldAddress, ...then, ...st.holder.slice(at.length + now.length)])?.[0];
  }

  /** A new root's origin key as the old root's: its node's old address by lineage (none for a node the patch made). */
  private toOld(k: string): string | undefined {
    if (k[0] !== 'T') return k;
    const was = this.work.originAt(keyIds(k));
    return was ? `T${was.join('/')}` : undefined;
  }

  /**
   * An affected use's override addresses, judged the old root against the new (memoized): one that named a node and
   * names none now is dangling (its node removed, its exposed name gone), one that names another node now rebound; in
   * a `set` an op wrote (or a use the patch made, or whose def an op set), one must name a node.
   */
  private setFindings(after: Node, changes: Changes, skO: Skeletons, skN: Skeletons): readonly SetFinding[] {
    if (this.findings) return this.findings;
    const out: SetFinding[] = (this.findings = []);
    for (const u of this.affected(after, changes)) {
      const host = resolveAddress(after, u.now);
      const draft = this.work.find(u.now);
      if (!host || !draft) continue;
      const oldHost = u.was ? resolveAddress(this.work.old, u.was) : undefined;
      const oldHeld = heldUses(this.d, oldHost);
      for (const h of heldUses(this.d, host)) {
        const key = h.rel.length ? (h.rel[1] as string) : this.d.keys.set;
        const written =
          draft.made ||
          !!draft.written?.has(siteKeyOf('params', key)) ||
          (!h.rel.length && !!draft.written?.has(siteKeyOf('params', this.d.keys.def)));
        const now = this.statuses(skN, h.use, h.rel.length ? undefined : u.now, inBody(this.d, after, u.now));
        const o = written ? undefined : oldHeld.find((x) => arrayEqual(x.rel, h.rel));
        const then =
          o && u.was
            ? this.statuses(skO, o.use, o.rel.length ? undefined : u.was, inBody(this.d, this.work.old, u.was))
            : undefined;
        for (const [k, { target: t, traced }] of now) {
          if ('wrong' in t && t.malformed) continue;
          const was = then?.get(k);
          const named = !!was && 'path' in was.target;
          let code: SetFinding['code'];
          let message: string;
          if ('path' in t) {
            // the same node by lineage, its anchors where they were written (S1: a node removed and another made)
            if (!named || !traced || !was.traced) continue;
            if (this.same(was.traced, (was.target as { path: Address }).path, traced, t.path)) continue;
            code = 'repr.patch.rebound';
            message = 'The node the override named is gone, and its address names another';
          } else {
            if (!(written ? 'missing' in t : named)) continue;
            code = 'repr.patch.dangling';
            message =
              'missing' in t ? "The override's address names no node of the instance" : 'The exposed name is gone';
          }
          const [index, at] = k.split('\u0000');
          const rel = [...h.rel, 'params', this.d.keys.set, 'children', Number(index), 'params', at];
          out.push({ code, message, site: { holder: draft, rel, value: '', run: [], runs: [] } });
        }
      }
    }
    return out;
  }

  /**
   * The override addresses link integrity judges dangling, which re-validation would call off the surface (an exposed
   * name gone): by their step paths, for apply to leave them to integrity's code.
   */
  danglingOverrides(after: Node, changes: Changes, stepPath: (d: Draft) => TreePath): Set<string> {
    const out = new Set<string>();
    for (const f of this.setFindings(after, changes, this.skeletons(this.work.old), this.skeletons(after)))
      if (f.code === 'repr.patch.dangling') out.add([...stepPath(f.site.holder), ...f.site.rel].join('/'));
    return out;
  }

  /** What each override address of a use's `set` names in its instance, op by op (`index\0key`), and its trace. */
  private statuses(sk: Skeletons, use: Node, holder: Address | undefined, body: boolean) {
    const out = new Map<string, { readonly target: OverrideTarget; readonly traced?: Traced }>();
    sk.place(use, holder, body, undefined, undefined, (o: IdOp, key, state) => {
      const t = sk.target(state, o[key]!);
      out.set(`${o.index}\u0000${key}`, { target: t, ...('path' in t ? { traced: traceIn(sk, state, t.path) } : {}) });
      return t;
    });
    return out;
  }
}

/** An override address judged: its code and the site reported. */
interface SetFinding {
  readonly code: 'repr.patch.dangling' | 'repr.patch.rebound';
  readonly message: string;
  readonly site: LiveSite;
}

/**
 * A ref with its id run replaced by `ids` (an absolute one's; a relative one's printed from `holder`, its holder now),
 * the forms after the run kept: a string as a string, an atom as an atom.
 */
function withRun(value: RefValue, ids: Address, holder: Address | undefined): RefValue | undefined {
  const p = patternOf(value);
  if (!p) return undefined;
  let run = 0;
  while (run < p.segments.length && typeof p.segments[run] === 'string') run++;
  const rest = p.segments.slice(run);
  let pattern: AddressPattern;
  if (p.up === undefined) pattern = { segments: [...ids, ...rest], subtree: p.subtree };
  else {
    if (!holder) return undefined;
    let common = 0;
    while (common < holder.length && common < ids.length && holder[common] === ids[common]) common++;
    pattern = { segments: [...ids.slice(common), ...rest], subtree: p.subtree, up: holder.length - common };
  }
  const text = printPattern(pattern);
  if (text === refText(value)) return value;
  return typeof value === 'string' ? text : address(text);
}
