# Change classes: what kind of change a patch made, read from its net changes with no walk of the tree

## Intent

A holder that computes from a tree (a compiler, a renderer's adapter, an index) wants to redo the least after an edit.
The hash says that something changed; `Changes` says where; neither says what kind of change it was: a node made or
removed (rebuild below it), a value set (re-run what read it), a node renamed or moved (re-key, nothing to recompute),
children reordered (nothing, unless order means something), a remark (nothing at all). `repr` classes every change of
a patch, from the apply's net `Changes`, in time proportional to the changes and not to the tree, so every holder reads
the same classes (R8).

## Precedents

- Mol\*'s own state tree (`updateTree`): taken, the difference between two trees decides what runs, with params
  updates apart from structural ones; not taken, transformer-specific update functions (a holder's).
- React's reconciliation and keyed children: taken, a keyed move is not a rebuild; not taken, position as identity.
- Build systems' early cutoff (Shake, Bazel): taken, a change that leaves an input's content equal re-runs nothing
  (the remark class); the keys are the holder's.

## Decision

### C1 The classes

| Class | From | At | With |
|---|---|---|---|
| `structural` | `made` (insert, replace), `removed`; a reorder under a kind its language declares ordered | the node (removed: its old address) | |
| `value` | `params` keys set or unset by an op (`where` params or custom) | the node | `keys`, `where`; `rows` for a column range ([column ranges](column-ranges.md)) |
| `relink` | keys changed only by a ref rewrite: what they name is the same node at another address (the authors, 2026-12-08: "Agree all four") | the referrer | `keys`, `where` |
| `rename` | `moved` within one parent with another id | the node's new address | `was` |
| `reparent` | `moved` to another parent (renamed or not) | the new address | `was` |
| `order` | `reordered`: a parent whose kept children's relative order changed | the parent | |
| `remark` | `remarks` ([remarks](remarks.md)) | the node | |

```ts
// @molstar/core/repr/patch
export type ChangeClass = 'structural' | 'value' | 'relink' | 'rename' | 'reparent' | 'order' | 'remark';
export interface ClassedChange {
  readonly class: ChangeClass;
  readonly at: Address;
  readonly was?: Address;
  readonly keys?: readonly string[];
  readonly where?: Where;
  readonly rows?: readonly ColumnRows[];   // a value change's rows, by key ([column ranges](column-ranges.md), K1)
  readonly removed?: true;                  // a structural entry for a node removed: `at` is its old address
}
export function classifyChanges(changes: Changes, options?: { readonly language?: Language }): readonly ClassedChange[];
```

- **Net and total**: one entry a node and class; a node whose keys were both set by an op and rewritten has a `value`
  entry for the first and a `relink` entry for the second, never one key in both; every entry of `Changes` lands in a
  class (a parent in
  `children` only because its children were made, removed or moved has no entry of its own). A node made is never
  also `value`; a reparent's inherited inputs are the holder's to read (`was` and `at` say where it came from).
- **Ordered children are the language's**: `KindSpec.ordered: true` (a kind whose children's order is meaning)
  promotes `order` to `structural` when `classifyChanges` is given the language; without one, `order`.
- **What the tree cannot see is the holder's**: a resource that resolves to other bytes, a declaration or an
  implementation of another version: no patch, no class here.

### C2 What `Changes` records

- **`reordered`**: the parents whose kept children's relative order changed, in the new root (apart from `children`, which
  also holds membership changes), each `{ at, kind }`: the kind travels with the address, so `classifyChanges` decides
  `ordered` from the language alone, with no root to resolve addresses in.
- **A removed node's class is marked** (`ClassedChange.removed`): its old address and a made node's new one at the same path
  are told apart. A node replaced and then moved is one `structural` entry carrying `was`.
- **`ParamChange.relinked`**: a ref rewrite no key names (an argument, an anonymous child) on a node whose entry
  exists for other keys, so its `relink` is never folded away.
- **`ParamChange.rewritten`**: the keys of a `params` entry changed only by ref rewriting (otherwise folded into
  `params`).
- **`ParamChange.rows`**: `readonly ColumnRows[]`, one entry a column a `set-rows` wrote: its key, its `path` inside
  the key's value and its `RowSet` ([column ranges](column-ranges.md), K1, K2).
- **`remarks`** ([remarks](remarks.md), M3).

All computed by the apply's draft as it records the rest of `Changes`: no walk of the tree.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `KindSpec.ordered` | `false` | most children are a set by id | ordered by default: every reorder rebuilds |

## Rejected alternatives

- **Classes as a holder's derivation** from `Changes` and the two roots: every holder would write the same walk, and
  rewrites and reorders cannot be told apart from today's `Changes` without one.
- **Classes on each op**: an op's class depends on what later ops in the patch did (an insert then a remove is
  nothing); the net change is the truth, as `Changes` already is.
- **A `resolution` class in the tree**: what a reference resolves to is outside the tree and its hash.

## Consequences

**Fits**: net `Changes` (made, params, children, removed, moved) is most of it; the apply's draft already knows each
node's origin, its moves and its rewrites.

**Changes a public API**: `ChangeClass`, `ClassedChange`, `classifyChanges` (`repr/patch`); `RowSet`, `ColumnRows`; `Changes.reordered`,
`Changes.remarks`, `ParamChange.rewritten`, `ParamChange.rows` (`repr/schema`); `KindSpec.ordered`. Additive: no
composer reads them until it wants to; `merge3`'s `changes` (ours to the merged root) gains them too.

**Order**: after [remarks](remarks.md) (the `remark` class) and with [column ranges](column-ranges.md) (`rows`);
classes for a range are tested in the range lane.

**Risks**:

- *Net bookkeeping*: a move out and back, a reorder then a remove, a rename then a rewrite of a ref to it: each must
  land in one class. Guarded by a property test against an oracle that walks both roots (seeded patches, with and
  without a language), and the patch conformance suite's cases gaining their expected classes.
- *Diff and merge*: `diff` gives no moves across parents and no renames, so its patches class as structural where a
  written patch would class as `reparent`; stated, not changed (a holder wanting re-keying keeps written patches).
- *Cost*: proportional to `Changes`; measured on `scale.test.ts`'s spec (10 renames, 10 reorders) at under 0.1 ms.

## Tensions

- **A reparent's inherited inputs**: a node moved under another parent may read different inherited values; the tree
  cannot know what a holder inherits. Settled: `reparent` with `was`, the rest the holder's.
- **`diff`'s classes against a writer's**: the same two revisions class differently from a diff and from the written
  patch. Carried: a diff that infers moves and renames is its own need.

## Self-check

- **The claim**: every holder can redo the least after a patch from the classes alone, computed in time proportional to
  the change.
- **Negated**: if a class needed the whole tree (a reorder detected by comparing child lists), the cost would be the
  tree's and two holders would compute it apart.
- **What the negated world explains**: why `Changes` gains `reordered` and `rewritten` from the draft that already
  knows them. Built here; move inference in `diff` carried.

## In the specs

| Decision | Where |
|---|---|
| The seven classes, `classifyChanges`, one entry a node and class | repr-patches › Patches |
| `Changes.reordered`, `rewritten`, `rows`, `remarks` | repr-patches › Patches |
| `KindSpec.ordered` | repr-schema › Schema |
