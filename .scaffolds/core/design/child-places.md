# Child places: insert, remove and move among siblings where some have no id, by index, each with its inverse

## Intent

A child with no id has no address, so `insert`, `remove` and `move` under a parent holding one are
`repr.patch.unaddressable`, and `diff` writes a `replace` of the parent. A language whose trees hold id-less children
among named ones (statements in a body, items of a sequence, value forms as children) then changes a whole parent for
one item: a `structural` class at the parent where one item was made, an inverse as large as the parent, a coarser
`merge3` (two writers adding to one body always conflict). Once built, a patch inserts, removes and moves a child at
an index under any parent, the inverse restores it exactly, `diff` writes the fewest such ops, and the change classes
and `merge3` see one item (R15).

## Precedents

- JSON Patch (RFC 6902) array indices: taken, a position by index, exact on the document it was made for; not taken,
  `-` for the end (`last: true` is the place's already).
- Operational transformation and list CRDTs: their position transforms are not taken: `repr` refuses a stale patch
  and rebases by `merge3`, so an index is read on the exact base only.
- `repr`'s own `remark` op reaching `['children', i]`: taken, an id-less child is named by its index under its
  nearest addressed parent.

## Decision

### P1 The ops

```ts
// @molstar/core/repr/patch (shapes in schema)
export type Place = { readonly after: string | null } | { readonly last: true } | { readonly index: number };
export interface RemoveOp { readonly op: 'remove'; readonly at: Address; readonly child?: number }
export interface MoveOp { readonly op: 'move'; readonly at: Address; readonly child?: number;
                          readonly parent: Address; readonly place: Place; readonly rename?: string }
// @molstar/core/repr/schema
export interface ChildPlace { readonly at: Address; readonly index: number }  // a parent's address, a child's index
export interface Changes { /* … as built */ readonly madeChildren?: readonly ChildPlace[];
                           readonly removedChildren?: readonly ChildPlace[] }
export interface ClassedChange { /* … as built */ readonly child?: number }
```

- **An index place** `{ index: i }`: `0 ≤ i ≤` the parent's child count before the op (for a move, the moved node not
  counted, as an `after` place counts it); the node lands at index `i`. `insert` with an index place takes a node with
  or without an id (an id still unique among its siblings).
- **`child`** on `remove` and `move`: `at` is then the parent and the op takes its child at that index (`0 ≤ child <`
  the count), with or without an id. Without `child`, `at` is the node. An id-less node takes an index place wherever it goes (a `move` of one to a parent of id'd children
  only with `after` or `last` is `repr.patch.id`, as its insert is). A `move` with `child` of an id-less node takes no
  `rename` (`repr.patch.id`: no op takes an id away, so no inverse could). A `move` with `child` of a node
  with an id is that node's move: its address moves as any move's (refs follow, the cycle check against
  `[...at, id]`, exposed names follow).
- **One form per parent, read before each op**: for each parent an op reads (its target's and its place's, apart), on
  the tree as the earlier ops left it: under a parent holding an id-less child, `insert`, `remove` and `move` take an
  index place and `child`; every other place (`after`, `first`, `last`) and a target by address there is
  `repr.patch.unaddressable`. Under a parent of id'd children only both forms are read. `set`, `unset`, `replace`,
  `remark` and `set-rows` by the address of an id'd child under either parent are as any. Why: an `after` place
  cannot name an id-less sibling; an index is exact on the revision it was made for.
- **Issues**: an index out of range `repr.patch.place`; a `child` out of range `repr.patch.target`; an index or a
  `child` not a non-negative integer, or an index beside `after`, `first` or `last`, `repr.patch.op`.
- **Inverses**, in the forward op's form part by part, the index form wherever the op read an index or the node has
  no id: an insert at `i` is undone by a remove of child `i`; a remove of child `i` by
  an insert at `i` of the removed subtree; a move by the move back, from its new index to its old. Applied in order on
  the exact revision (a stale patch is refused), an index names one child. Why: the inverse restores the place, which
  is all the need asks.
- **Lineage, not position**: the patch work knows each kept child of a parent by its index in the old root (set when
  the parent's children are first read), never by the node object (one object may sit at two indices). Everything
  that compares the old root with the new reads id-less children by lineage: net `Changes`, `reordered`, the ref index
  (a site below an id-less child found by its old indices), link integrity's same-place exception (a node's old self is its origin, or inside a replacement the replaced
  node's child at its first index; a node an op inserted has none), the inverse's restoring sets (a removed id-less
  child's refs set back by a replace of its nearest old ancestor with an address, a ref there that dangled in the old
  root needing `allowDangling`), and remark changes (a `remark` op at `['children', i]` recorded
  on that child, its path in the new root computed at the end).
- **Net changes**: `madeChildren` lists an id-less child made, at its parent's address and its index in the new root;
  `removedChildren` one removed, at its index in the old root; both net (an id-less child inserted then removed in one
  patch is in neither). An id'd child made or removed by index is in `made` and `removed` as any. `reordered` holds a
  parent whose kept children (id-less ones by lineage) changed relative order.
- **A stored patch's** `at` and `parent` follow moves and renames as any op's; its indices are read as written. The
  override patch language takes both forms, an instance's id-less children reached by index under an addressed node;
  the instance skeleton's dry run (`readIdOps`, the override run) reads index ops as the patch work does, never
  leaving one out.
- **The patch as a tree**: a place `:index i`, a target `:child i`, both integers from 0 in the patch language's kinds.

### P2 `diff`

- **The form by parent**: under a parent with an id-less child in `a` or in `b`, the index form; else the forms as
  for any parent, so a diff of trees with id'd children only is unchanged. Duplicate ids under a parent still give a `replace`
  of it.
- **Matching**: the two child lists as sequences of keys (an id, or an id-less child's meaning hash), matched by a
  longest common subsequence (deterministic: the common prefix and suffix first, then Myers' O((n+m)·D) greedy walk). An id'd child outside it, present on both sides, is moved (its refs keep it); an id-less child is
  never moved: it is removed and inserted. A changed id-less child is a remove and an insert at its index; a kept id'd
  child is descended into. Past 10^6 steps of the walk (diagonals visited and steps along them) under one parent (an internal bound, no
  option) the parent is replaced. Why: a longest common subsequence of duplicable keys has no O(n log n)
  form; the bound keeps `diff` near-linear in practice and correct always.
- **Emission**, every index valid in order: removes from the right (old indices), then `b`'s children left to right, each out of the run moved or inserted right after its
  predecessor in `b` as the earlier ops left the list (so the run keeps its order and each child gets one op); then descents; then `remark` ops for
  matched id-less children whose remarks differ, at `b`'s indices `['children', i]`.

### P3 Change classes

- An id-less child made or removed is `structural` at its parent's address with `child` its index (the new root's
  for made, the old root's for removed, with `removed: true`). An id'd child made or removed by index is classed as
  any made or removed node. An id-less child moved to another parent is a removed and a made entry, each with `child` (it has no address
  for `reparent`'s `was`). A reorder by index within a parent is `order` at the parent (`structural` under an
  `ordered` kind, as any). Why: a holder rebuilds one item, not the parent.

### P4 `merge3`

- **A parent with an id-less child in the base, ours or theirs is one key for its child list**: every insert, remove
  and move under it (with or without an id) and every `remark` at `['children', i…]` below it belongs to that key.
- **The two sides' lists**: equal when their key sequences (ids, meaning hashes) and the remarks of their id-less
  children are equal: merged once. One side alone changed the list: its list ops applied in diff order, then its
  remarks. Both changed it, unequally: an `order` conflict at the parent, ours kept, `ours` and `theirs` the list ops
  and those remarks; an id'd child both sides inserted there is in it (never an `insert` conflict). A remark of an id-less child on one side and a list change on the other conflict as `order` too. An
  id'd child one side removes by index is a remove of that node: a change of the other side under it conflicts as
  `remove`. A list op in a conflict takes its whole list with it.
  When neither side made, removed or moved a child in the list, remark-only edits merge per child path, as by node:
  the indices name the same children in all three roots, so a remark per child is exact and symmetric. Changes inside id'd children merge by node as any. Why: indices from two sides cannot be placed against each other without a position transform,
  which `repr` does not have; a conflict is exact and no worse than a replace of the parent on each side.

## Rejected alternatives

- **Positions by neighbour content** (after the child whose hash is h): ambiguous among equal siblings, and a hash
  changes with the child. Rejected.
- **Synthetic ids for id-less children**: an id is meaning and moves the hash. Rejected.
- **Index transforms in `merge3`**: the gain (two writers adding to one id-less list) is real but not asked; a later
  design. Rejected for now.

## Consequences

- `schema/ops.ts` (the shapes, `patchKinds`, `readIdOps`), `schema/changes.ts` (`madeChildren`, `removedChildren`),
  `schema/override-run.ts` (the dry run), `patch/work.ts` (place and target by index, lineage, the inverses),
  `patch/apply.ts` (the same-place exception, the restoring sets), `patch/remark-ops.ts`, `patch/language.ts`,
  `patch/override.ts`, `patch/diff.ts` (the matching and the bound), `patch/classes.ts`, `patch/merge.ts` (the child
  list as one key), `patch/ref-index.ts` (sites found by old indices through lineage; chunks kept by node and position, so an
  insert at `k` re-walks the siblings after `k`, as for id'd siblings).
- The patch conformance suite gains each op by index with its inverse, under a parent of id-less children only and of
  mixed children; diff's and merge's laws gain id-less children in their seeded generators (with a medium sweep).
- `conformance.ts`'s `repr.patch.unaddressable` case (an insert with `last` under a parent of id-less children)
  keeps its meaning: every non-index place there is refused.

## Tensions

- **Coarse merge against exact inverses**: settled for this slice: exact ops and classes, a conservative merge.
- **The diff bound**: beyond it the parent is replaced; a holder sees a coarser class for very wide id-less lists.

## Self-check

- Claim: an index op's inverse restores the tree exactly, `diff` gives ops whose apply gives `b`, and `merge3` stays
  symmetric.
- Negated: an index read against a list another op of the same patch shifted. The negated world explains an inverse
  restoring the wrong child; the inverse law is a seeded property over patches of several index ops under one parent.
- Built: P1–P4; carried: index transforms in `merge3`.

## In the specs

| Decision | Where | Lane |
|---|---|---|
| P1 the index place and `child`, one form per parent, the inverses | repr-patches › Patches | PLACES |
| P2 `diff` by sequence of keys, the bound | repr-patches › Patches | PLACES |
| P3 classes of an id-less child | repr-patches › Patches | PLACES |
| P4 the child list as one key | repr-merge › Merge | PLACES |
| R18 no empty list left by a patch | repr-patches › Patches | PLACES |
| P1 index ops in an override, `.` a parent | repr-definitions › Definitions › The surface | GATE2 |
