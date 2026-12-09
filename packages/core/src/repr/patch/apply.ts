/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Applying a patch (_spec/patches.md "Patches", A patch, All or nothing, With a language), in order: the checks
// (result, then base); the ops, all or nothing, by structural sharing; normalization of what they made; refs following
// a move or a rename; validation of what changed, by how each object came to be; link integrity, the old root against
// the new; the language's validators; the result check. The caller's root is never touched.

import { NoChanges } from '../schema/changes.js';
import { revalidateUses } from '../schema/revalidate.js';
import { columnSpecAt } from '../schema/rows.js';
import {
  type Changes,
  type Language,
  type ParamChange,
  normalize,
  normalizeValue,
  type ValidateOptions,
  validateChanges,
} from '../schema/index.js';
import {
  type Address,
  hasErrors,
  type Issue,
  isNode,
  issueOf,
  type Node,
  own,
  printAddress,
  resolveAddress,
  revisionOf,
  type TreePath,
  type Value,
  valuesEqual,
} from '../tree/index.js';
import {
  type ApplyOptions,
  MaxOps,
  type Op,
  type Patch,
  type PatchCode,
  PatchIssues,
  type PatchResult,
  type Where,
} from './patch.js';
import { valueAtPath } from '../tree/path.js';
import { isAddressAtom } from '../tree/values.js';
import { DefRefs } from './def-refs.js';
import { deferDerive, LiveRefs, type LiveSite } from './ref-index.js';
import { RefPass, type Step } from './ref-pass.js';
import {
  heldRecords,
  holderBelow,
  holderOf,
  keyOfSite,
  moved,
  movedBack,
  type RefValue,
  refText,
  relativeOf,
  rewriteRefAt,
  siteKey,
  Unresolved,
} from './refs.js';
import { sameAddress } from './paths.js';
import { changesOf } from './net-changes.js';
import { type Draft, type Normalizer, Work } from './work.js';

const refuse = (...issues: Issue[]): PatchResult => ({ ok: false, issues });
const issue = (code: PatchCode, message: string, path: TreePath) =>
  issueOf(PatchIssues, code, message, { path, hint: PatchIssues.codes[code].hint });

/** Normalization of what a patch makes, by the language (internal: the override work reads it too). */
export function normalizerOf(language: Language, options: ValidateOptions): Normalizer {
  const languages = (id: string) => (id === language.id ? language : options.languages?.(id));
  return {
    node: (n) => normalize(language, n, { languages }),
    value: (kind, key, v) => {
      const spec = own(language.kinds, kind);
      const t = spec?.params ? own(spec.params, key) : undefined;
      return t ? normalizeValue(t, v, { languages }) : v;
    },
    column: (kind, key, path, v) => {
      const spec = own(language.kinds, kind);
      const p = spec?.params ? own(spec.params, key) : undefined;
      const t = p && columnSpecAt(p, path);
      // a category's missing values typed too: validation says where none is allowed, by row
      return t ? normalizeValue({ ...t, missing: true }, v, { languages }) : undefined;
    },
  };
}

/** Applies a patch to a root: a new revision with the patch's inverse and what changed, or the issues refusing it. */
export function applyPatch(root: Node, patch: Patch, options: ApplyOptions = {}): PatchResult {
  // a revision is named by both hashes (revisionOf): a remark-only patch is not already applied
  const revision = revisionOf(root);
  const language = options.language;
  let refs: { refs?: 'rewritten' | 'not-rewritten' } = language ? {} : { refs: 'not-rewritten' };
  if (patch.result !== undefined && patch.result === revision)
    return { ok: true, changed: false, root, revision, changes: NoChanges, issues: [], ...refs };
  if (patch.base !== undefined && patch.base !== revision)
    return refuse(issue('repr.patch.stale', 'The patch was made against another revision', ['params', 'base']));
  if (options.requireBase && patch.base === undefined)
    return refuse(issue('repr.patch.base', 'The patch names no revision it was made against', ['params']));
  if (!Array.isArray(patch.ops)) return refuse(issue('repr.patch.op', 'A patch has a list of ops', ['children']));
  const maxOps = options.maxOps ?? MaxOps;
  if (patch.ops.length > maxOps) return refuse(issue('repr.patch.limit', `More than ${maxOps} ops`, ['children']));

  const validate = options.validate ?? {};
  const work = new Work(root, language ? normalizerOf(language, validate) : undefined);
  // one ref index for the apply, derived across the ops (without a language, of the address atoms alone)
  const live = new LiveRefs(work, language, options.validate);
  work.listener = live;
  // with definitions, the refs through uses (def-refs.ts): followed by a move inside a body, judged at the end
  const defs = language?.definitions ? new DefRefs(work, live, language, options) : undefined;
  let moves = 0;
  for (let i = 0; i < patch.ops.length; i++) {
    const op = patch.ops[i];
    const before = defs?.bodyMove(op) ? work.finalize() : undefined;
    const failed = work.apply(op, i);
    if (failed) return refuse(failed);
    // refs follow a move or a rename, op by op: a ref an earlier op wrote follows a later move
    for (; moves < work.moves.length; moves++) {
      const m = work.moves[moves];
      live.move(m.from, m.to);
      if (before) defs!.rewrite(before, work.finalize(), m.from, m.to);
    }
  }
  if (!language && live.rewritten) refs = { refs: 'rewritten' };

  let after = work.finalize();
  let next = revisionOf(after);
  const changed = next !== revision;
  if (!changed) {
    after = root;
    next = revision;
  }
  let changes = changed ? changesOf(work) : NoChanges;
  const issues: Issue[] = [];
  const needs: { allowDangling?: true; allowRebind?: true } = {};
  let fixups: Op[] = [];
  if (changed) {
    if (language) {
      const found = validateChanges(language, after, changes, validate);
      // the uses an edit of a def reaches, transitively, re-validated: what the edit made wrong in them
      if (defs) {
        const again = revalidateUses(
          language,
          root,
          after,
          defs.affected(after, changes),
          defs.reparameterized(after, changes),
          validate,
        );
        const said = new Set(found.map((i) => `${i.code}\u0000${(i.path ?? []).join('/')}`));
        // an override address whose exposed name is gone is integrity's to judge: dangling (_spec/patches.md "Patches",
        // Link integrity, Through uses)
        const dangling = again.some((i) => i.code === 'repr.schema.def.surface')
          ? defs.danglingOverrides(after, changes, stepPath)
          : undefined;
        for (const i of again) {
          const at = (i.path ?? []).join('/');
          if (i.code === 'repr.schema.def.surface' && dangling?.has(at)) continue;
          if (!said.has(`${i.code}\u0000${at}`)) found.push(i);
        }
      }
      if (hasErrors(found)) return refuse(...found);
      issues.push(...found);
    }
    // without a language, the address atoms alone are judged
    const links = linkIntegrity(after, work, live, changes, options, defs);
    if (hasErrors(links.issues)) return refuse(...links.issues);
    issues.push(...links.issues);
    if (links.unnamed.length) changes = namingNothing(changes, work, links.unnamed);
    // the allowances turned around: refs left dangling rebind on the way back, and the other way
    if (links.dangled) needs.allowRebind = true;
    if (links.rebound) needs.allowDangling = needs.allowRebind = true;
  }
  if (changed) {
    const restoring = restoringSets(root, work, live);
    fixups = restoring.fixups;
    if (restoring.dangling) needs.allowDangling = true;
    if (restoring.rebinds) needs.allowRebind = true;
  }
  if (changed) {
    for (const v of options.validators ?? []) {
      const found = v(root, after, changes);
      if (hasErrors(found)) return refuse(...found);
      issues.push(...found);
    }
  }
  if (patch.result !== undefined && patch.result !== next)
    return refuse(issue('repr.patch.result', 'The patch gave another revision than it says', ['params', 'result']));
  if (!changed) return { ok: true, changed: false, root, revision, changes, issues, ...refs };

  // the new root's ref index is derived from the old root's, when the old one exists, once the next apply reads it:
  // a chain of applies never builds from scratch, and a run of sets that read no index derives nothing
  deferDerive(root, after, language, options.validate);

  const inverse: Patch = { ops: [...work.inverse].reverse().concat(fixups), base: next, result: revision };
  return {
    ok: true,
    changed: true,
    root: after,
    revision: next,
    inverse,
    ...(Object.keys(needs).length ? { inverseNeeds: needs } : {}),
    changes,
    issues,
    ...refs,
  };
}

/** Why a ref names no node: a relative one with no holder to start from (or above the root) says so. */
const danglingWhy = (s: LiveSite) =>
  s.relative && s.runs === Unresolved
    ? 'The relative ref has no holder to start from: content with no address, or a step above the root'
    : 'The ref names no node';

/** The restoring entry of an anonymous node's refs: a replace of its addressed ancestor (no key is one). */
const ReplaceKey = '\u0000replace';

/** Whether a value may be a ref: a string (in a typed slot) or an address atom. */
const isRefValue = (v: unknown): v is RefValue => typeof v === 'string' || isAddressAtom(v);

/** Whether two values are the same ref: equal texts, a string and an atom alike (normalization makes one the other). */
const sameRef = (a: unknown, b: RefValue): boolean => isRefValue(a) && refText(a) === refText(b);

/**
 * A stored patch's step as the old root had it: its node there (a rewrite made the patch's node anew), and the holder
 * of its op's relative refs back where it was (it follows the moves as the op's `at` does).
 */
function oldStep(work: Work, h: Draft, step: Step | undefined): Step | undefined {
  if (!step) return undefined;
  const slot = valueAtPath(h.origin, step.rel);
  const outer = oldStep(work, h, step.outer);
  const holder = step.holder && movedBack(step.holder, work.moves);
  return { ...step, ...(isNode(slot) ? { slot } : {}), ...(outer ? { outer } : {}), ...(holder ? { holder } : {}) };
}

/** A draft's step path in the new root. */
function stepPath(d: Draft): TreePath {
  const out: (string | number)[] = [];
  for (let at = d; at.parent; at = at.parent) out.unshift('children', at.parent.kids!.indexOf(at));
  return out;
}

/**
 * Link integrity (Applying, step 6), judged on the old root against the new, through the apply's ref index: the refs
 * the ops wrote, made or rewrote, and those of the old root under an address the patch changed (removed, made, moved
 * from or to). Dangling: a ref that names no node, and named one in the old root or was written by this patch (a ref
 * that was in the old root with the same value at the same place and dangled there is not written). Rebound: a ref
 * the patch did not change whose target changed identity: it named no node and names one now, or the node it named
 * was removed or moved away and its address names another node.
 */
function linkIntegrity(
  after: Node,
  work: Work,
  live: LiveRefs,
  changes: Changes,
  options: ApplyOptions,
  defs?: DefRefs,
): { issues: Issue[]; dangled: boolean; rebound: boolean; unnamed: LiveSite[] } {
  const oldPass = live.oldPass;
  const newPass = new RefPass(after, live.language, options.validate);
  const issues: Issue[] = [];
  let dangled = false;
  let rebound = false;
  // refs a move rewrote that name no node now (their target removed after the move)
  const unnamed: LiveSite[] = [];

  const report = (code: 'repr.patch.dangling' | 'repr.patch.rebound', message: string, s: LiveSite) => {
    const at = work.addressOf(s.holder);
    const i = issueOf(PatchIssues, code, message, {
      path: [...stepPath(s.holder), ...s.rel],
      ...(at ? { address: printAddress(at) } : {}),
      hint: PatchIssues.codes[code].hint,
    });
    if (code === 'repr.patch.dangling') {
      dangled = true;
      issues.push(options.allowDangling ? { ...i, severity: 'warning' } : i);
    } else {
      rebound = true;
      if (!options.allowRebind) issues.push(i);
    }
  };
  const names = (pass: RefPass, run: Address, step?: Step) => pass.names(run, step);
  /** A ref the patch did not change: dangling if it named a node, rebound if its target changed identity. */
  const untouched = (s: LiveSite, before: boolean) => {
    const now = names(newPass, s.run, s.step);
    if (!now && before) report('repr.patch.dangling', danglingWhy(s), s);
    else if (now && !before) report('repr.patch.rebound', 'A ref that named no node names one now', s);
    else if (now && before && !s.step && resolveAddress(after, s.run)) {
      // a relative ref moved with its target names it at another address than its run in the old root (an address
      // a def resolver answers has no lineage: it names the resolver's def before and after)
      const origin = work.originAt(s.run);
      if (!origin || !sameAddress(origin, live.runBefore(s)))
        report('repr.patch.rebound', 'The node the ref named is gone, and its address names another', s);
    }
  };

  // a ref through a use, or an exposed step, is judged through its instance (def-refs.ts)
  const claimed: LiveSite[] = [];
  const claims = (s: LiveSite) => !!defs?.claims(s, after) && (claimed.push(s), true);
  for (const s of live.written()) {
    if (claims(s)) continue;
    const h = s.holder;
    const key = siteKey(s.rel);
    if (h.made) {
      // by lineage: an anonymous node's old self, or inside a replacement the replaced node's child at its index; a
      // node an op inserted has none
      const old = valueAtPath(work.oldSelf(h), s.rel);
      // the same ref at the same place, dangling before: not introduced
      if (sameRef(old, s.value) && !names(oldPass, s.run, s.step)) untouched(s, false);
      else if (!names(newPass, s.run, s.step)) report('repr.patch.dangling', danglingWhy(s), s);
    } else if (h.written?.has(key)) {
      if (!names(newPass, s.run, s.step)) report('repr.patch.dangling', danglingWhy(s), s);
    } else {
      // a key a move rewrote: its refs the move left alone are untouched
      const old = valueAtPath(h.origin, s.rel);
      if (old === s.value) untouched(s, names(oldPass, live.runBefore(s), oldStep(work, h, s.step)));
      else {
        // a ref a move took along: judged by what it named before and names now, as one left alone
        const was = isRefValue(old)
          ? live.runOf(old, h.origin, h.oldAddress, s.rel, oldStep(work, h, s.step))
          : undefined;
        const before = !!was && names(oldPass, was, oldStep(work, h, s.step));
        const now = names(newPass, s.run, s.step);
        if (!now) unnamed.push(s);
        if (!now && (before || !was)) report('repr.patch.dangling', danglingWhy(s), s);
        else if (now && !before) report('repr.patch.rebound', 'A ref that named no node names one now', s);
        else if (now && was && !s.step && resolveAddress(after, s.run)) {
          const origin = work.originAt(s.run);
          if (!origin || !sameAddress(origin, was))
            report('repr.patch.rebound', 'The node the ref named is gone, and its address names another', s);
        }
      }
    }
  }
  if (work.structural) {
    const seen = new Map<Draft, Set<string>>();
    const prefixes = [...changes.removed, ...changes.made, ...changes.moved.flatMap((m) => [m.from, m.to])];
    for (const p of prefixes) {
      for (const s of live.under(p, true, false)) {
        let set = seen.get(s.holder);
        if (!set) seen.set(s.holder, (set = new Set()));
        const k = s.rel.join('\u0000');
        if (set.has(k)) continue;
        set.add(k);
        if (claims(s)) continue;
        untouched(s, names(oldPass, live.runBefore(s), s.step));
      }
    }
  }
  defs?.judge(after, changes, claimed, { report, issues, stepPath });
  return { issues, dangled, rebound, unnamed };
}

/**
 * The nodes of a subtree taken out (removed, or made over by a replace) that the old root had: each as it was when
 * taken out, with its old root's node and address.
 */
function restored(
  work: Work,
  d: Draft,
  visit: (node: Node, origin: Node, at: Address, draft: Draft | undefined) => void,
) {
  const nodes = (n: Node, at: Address) => {
    visit(n, n, at, undefined);
    for (const c of n.children ?? []) if (c.id !== undefined) nodes(c, [...at, c.id]);
  };
  const drafts = (x: Draft) => {
    if (!x.kids && x.origin && x.base === x.origin && x.oldAddress) {
      // untouched below: the old root's own nodes, the draft's params aside
      visit(work.finalize(x), x.origin, x.oldAddress, undefined);
      for (const c of x.base.children ?? []) if (c.id !== undefined) nodes(c, [...x.oldAddress, c.id]);
      return;
    }
    if (x.origin && x.oldAddress && !x.made) visit(work.finalize(x), x.origin, x.oldAddress, x);
    for (const k of x.kids ?? []) drafts(k);
  };
  drafts(d);
}

/**
 * The inverse's restoring sets (The inverse and the allowances): every ref the inverse's moves would take along
 * without the forward patch having rewritten it is set back at the end of the inverse. Each ref is followed from where
 * the inverse has it (the new root, or the op that restores its value or node) through the inverse's later moves; one
 * that does not end as it was in the old root gets a `set` of its key's old value at its node's old address. Also
 * whether the inverse writes a ref that names no node (content restored with refs that dangled): it needs
 * `allowDangling`.
 */
function restoringSets(
  before: Node,
  work: Work,
  live: LiveRefs,
): { fixups: Op[]; dangling: boolean; rebinds: boolean } {
  const n = work.inverse.length;
  const moves: { pos: number; from: Address; to: Address }[] = [];
  work.inverseMeta.forEach((m, i) => {
    if (m?.kind === 'move') moves.push({ pos: n - 1 - i, from: m.from, to: m.to });
  });
  moves.sort((a, b) => a.pos - b.pos);
  const oldPass = live.oldPass;
  const records = heldRecords(live.language);
  // the old root's holders, read in it; the anonymous nodes' below, in `before`
  const old = records && { records, root: work.old };
  type Entry = {
    pos: number;
    /** `holder`: the address of the node holding the ref when the inverse ends (its old one), for a relative ref. */
    sites: {
      value: RefValue;
      run: Address;
      step?: Step;
      expected: Value | undefined;
      pos?: number;
      holder?: Address;
    }[];
  };
  /** By the old address of a node and a key: where the inverse last gives that key its value. */
  const entries = new Map<string, { at: Address; key: string; entry: Entry }>();
  const put = (at: Address, site: string, entry: Entry) => {
    // no op sets a data form's args: a node's args are set back by a replace of the node, as an anonymous node's refs
    // by a replace of its nearest addressed ancestor; such a replace restores every site, each judged from its own op
    const key = site === ReplaceKey || keyOfSite(site).where === 'args' ? ReplaceKey : site;
    const k = `${printAddress(at)}\u0000${key}`;
    const had = entries.get(k);
    if (key === ReplaceKey) {
      const sites = entry.sites.map((x) => ({ ...x, pos: entry.pos }));
      if (had) had.entry.sites.push(...sites);
      else entries.set(k, { at, key, entry: { pos: entry.pos, sites } });
      return;
    }
    if (!had || had.entry.pos < entry.pos) entries.set(k, { at, key, entry });
    else if (had.entry.pos === entry.pos) had.entry.sites.push(...entry.sites);
  };
  let dangling = false;

  // the values and nodes the inverse restores, from the op that restores them
  const firstKey = new Set<string>();
  work.inverseMeta.forEach((m, i) => {
    const op = work.inverse[i];
    const pos = n - 1 - i;
    if (m?.kind === 'key') {
      const d = m.draft;
      if (d.made || !d.origin || !d.oldAddress) return;
      const k = `${printAddress(d.oldAddress)}\u0000${m.key}`;
      if (firstKey.has(k)) return; // the first op on a key restores the old root's value: the last in the inverse
      firstKey.add(k);
      if (op.op !== 'set') return;
      const sites: Entry['sites'] = [];
      const { where, key } = keyOfSite(m.key);
      const holding = { [where]: { [key]: op.value } };
      oldPass.walkKey(
        d.origin.kind,
        key,
        op.value,
        (rel, value, step) => {
          const run = live.runOf(value, holding, d.oldAddress, rel, step);
          // a stored op's value: its op's holder (the old root's walk: where the inverse leaves it)
          const holder = step ? step.holder : holderOf(holding, d.oldAddress, rel, old);
          if (run)
            sites.push({ value, run, step, expected: valueAtPath(d.origin, rel), ...(holder ? { holder } : {}) });
        },
        where as Where,
        d.oldAddress,
      );
      put(d.oldAddress, m.key, { pos, sites });
    } else if (m?.kind === 'node') {
      if (op.op !== 'insert' && op.op !== 'replace') return;
      // the content the inverse restores, by lineage: each node of it the old root had, at its old address
      const d = m.draft;
      if (d.id === undefined && !d.oldAddress) {
        // a child with no id the inverse inserts again: its refs as it restores them, set back by a replace of its
        // nearest old ancestor with an address when the inverse's later moves take them along; a ref there that
        // dangled in the old root is written again, and needs `allowDangling`
        const owner = work.oldOwner(d);
        const was = work.oldSelf(d);
        if (op.op !== 'insert' || !owner?.oldAddress || !was) return;
        const at = owner.oldAddress;
        oldPass.walkSubtree(op.node, (tail, rel, value, step) => {
          const run = live.runOf(value, undefined, undefined, rel, step);
          if (!run) return;
          if (!oldPass.names(run, step)) dangling = true;
          let o: Node | undefined = was;
          for (const j of tail) o = o?.children?.[j];
          put(at, ReplaceKey, { pos, sites: [{ value, run, step, expected: valueAtPath(o, rel) }] });
        });
        return;
      }
      restored(work, d, (node, origin, at, draft) => {
        oldPass.walkNode(
          node,
          (rel, value, step) => {
            const run = live.runOf(value, node, at, rel, step);
            const holder = step ? step.holder : holderOf(node, at, rel, old);
            const site = { value, run: run!, step, expected: valueAtPath(origin, rel), ...(holder ? { holder } : {}) };
            if (run) put(at, siteKey(rel), { pos, sites: [site] });
          },
          at,
        );
        // its anonymous children's subtrees: no address, so set back by a replace of this node; a ref there that
        // dangled in the old root is written by the inverse (made content), and needs `allowDangling`
        node.children?.forEach((c, i) => {
          if (c.id !== undefined) return;
          // by lineage where the draft read its children (an index op may have moved them), else by place
          const was = draft?.kids ? work.oldSelf(draft.kids[i]) : origin.children?.[i];
          oldPass.walkSubtree(c, (tail, rel, value, step) => {
            const run = live.runOf(value, undefined, undefined, rel, step);
            if (!run) return;
            if (!oldPass.names(run, step)) dangling = true;
            let o: Node | undefined = was;
            for (const j of tail) o = o?.children?.[j];
            put(at, ReplaceKey, { pos, sites: [{ value, run, step, expected: valueAtPath(o, rel) }] });
          });
        });
      });
    }
  });
  // the refs of the new root the inverse's moves may take along, from its first op: a relative one whose holder
  // moves apart from its target too, so every relative ref is followed
  if (moves.length) {
    const seen = new Map<Draft, Set<string>>();
    for (const m of [...work.moves, undefined]) {
      for (const s of m ? live.under(m.to) : live.allRelatives()) {
        const h = s.holder;
        const key = siteKey(s.rel);
        if (h.made || !h.origin || h.byOp?.has(key)) continue;
        // a node without an address (an anonymous child: a data form's args) is set back by a replace of its nearest
        // ancestor that has one, with that ancestor as the old root has it
        const owner = work.oldOwner(h);
        if (!owner?.oldAddress || owner.made) continue;
        let set = seen.get(h);
        if (!set) seen.set(h, (set = new Set()));
        const k = s.rel.join('\u0000');
        if (set.has(k)) continue;
        set.add(k);
        // where the inverse leaves the holder: a stored op's, back through the moves
        const holder = s.step
          ? s.step.holder && movedBack(s.step.holder, work.moves)
          : owner === h
            ? holderOf(h.origin, h.oldAddress, s.rel, old)
            : undefined;
        put(owner.oldAddress, owner === h ? key : ReplaceKey, {
          pos: -1,
          sites: [
            {
              value: s.value,
              run: s.run,
              step: s.step,
              expected: valueAtPath(h.origin, s.rel),
              ...(holder ? { holder } : {}),
            },
          ],
        });
      }
    }
  }

  // the inverse's moves after a position, indexed once a position
  const after = new Map<number, typeof moves>();
  const movesAfter = (pos: number) => {
    let ms = after.get(pos);
    if (!ms) after.set(pos, (ms = moves.filter((m) => m.pos > pos)));
    return ms;
  };
  const fixups: Op[] = [];
  for (const { at, key: site, entry } of entries.values()) {
    let off = false;
    for (const s of entry.sites) {
      let v = s.value;
      const from = s.pos ?? entry.pos;
      v = followInverse(v, s.holder, movesAfter(from));
      if (s.expected === undefined || !valuesEqual(v, s.expected)) off = true;
    }
    // the inverse writes the key when an op of it restores the key or its node, or a set at its end does
    if (!off && entry.pos < 0) continue;
    if (site === ReplaceKey) {
      // an anonymous node's ref: its addressed ancestor made over as the old root has it, its refs judged there
      const node = resolveAddress(before, at);
      if (!off || !node) continue;
      fixups.push({ op: 'replace', at, node });
      oldPass.walkSubtree(
        node,
        (tail, rel, v, step) => {
          const run = live.runOf(
            v,
            {},
            holderBelow(node, at, tail, rel, records && { records, root: before }),
            [],
            step,
          );
          if (run && !oldPass.names(run, step)) dangling = true;
        },
        at,
      );
      continue;
    }
    const { where, key } = keyOfSite(site) as { where: Where; key: string };
    const node = resolveAddress(before, at);
    const record = node?.[where];
    const value = record ? own(record, key) : undefined;
    if (value === undefined || !isNode(node)) continue;
    if (off) fixups.push({ op: 'set', at, key, value, ...(where === 'custom' ? { where } : {}) });
    // a ref it writes that dangled in the old root, as the old root holds it: a stored patch's ref by the old root's
    // dry run of the step as it was there (a restored step may hold an `at` a move rewrote)
    oldPass.walkKey(
      node.kind,
      key,
      value,
      (rel, v, step) => {
        const run = live.runOf(v, node, at, rel, step);
        if (run && !oldPass.names(run, step)) dangling = true;
      },
      where,
      at,
    );
  }
  // content the inverse makes again that a ref of the old root named: the ref names a node the inverse made (its
  // identity changed, from the inverse's side) unless the inverse writes it
  let rebinds = false;
  for (const m of work.inverseMeta) {
    if (rebinds || m?.kind !== 'node') continue;
    // by lineage: a node moved into the content before it was taken out counts at its own old address
    restored(work, m.draft, (_node, _origin, at) => {
      if (!rebinds && live.namedInOld(at)) rebinds = true;
    });
  }
  return { fixups, dangling, rebinds };
}

/**
 * A ref the inverse's moves after it take along: a relative one from where its holder is at each move, the holder
 * followed back from `holder` (where the inverse leaves it) through the moves.
 */
function followInverse(
  value: RefValue,
  holder: Address | undefined,
  moves: readonly { from: Address; to: Address }[],
): RefValue {
  let v = value;
  if (!relativeOf(v) || !holder) {
    for (const m of moves) v = rewriteRefAt(v, undefined, undefined, m.from, m.to);
    return v;
  }
  let h = holder;
  for (let i = moves.length - 1; i >= 0; i--) h = moved(h, moves[i].to, moves[i].from);
  for (const m of moves) {
    const next = moved(h, m.from, m.to);
    v = rewriteRefAt(v, h, next, m.from, m.to);
    h = next;
  }
  return v;
}

/**
 * `changes` with the keys of rewritten refs that name no node now out of `rewritten` (a relink names the node it named
 * at another address; one whose node a later op removed is a value change). A ref no key names stays a keyless relink.
 */
function namingNothing(changes: Changes, work: Work, sites: readonly LiveSite[]): Changes {
  const out = new Map<ParamChange, Set<string>>();
  for (const s of sites) {
    const at = work.addressOf(s.holder);
    const [where, key] = s.rel;
    if (!at || (where !== 'params' && where !== 'custom') || typeof key !== 'string') continue;
    const p = changes.params.find((c) => c.where === where && sameAddress(c.at, at));
    if (!p?.rewritten?.includes(key)) continue;
    let keys = out.get(p);
    if (!keys) out.set(p, (keys = new Set()));
    keys.add(key);
  }
  if (!out.size) return changes;
  const params = changes.params.map((p) => {
    const gone = out.get(p);
    if (!gone) return p;
    const { rewritten, ...rest } = p;
    const kept = rewritten!.filter((k) => !gone.has(k));
    return kept.length ? { ...p, rewritten: kept } : rest;
  });
  return { ...changes, params };
}
