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
                          readonly parent: Address; readonly place: Place; readonly id?: string }
```

- **An index place** `{ index: i }`: the new node's index among the parent's children after the op, `0 ≤ i ≤` their
  count without it. `insert` with an index place takes a node with or without an id (an id still unique among its
  siblings).
- **`child`** on `remove` and `move`: `at` is then the parent and the op takes its child at that index, with or
  without an id. Without `child`, `at` is the node, as today.
- **Under a parent with an id-less child**, `insert`, `remove` and `move` take an index place and `child`; an `after`
  place or a target by address there stays `repr.patch.unaddressable`. Elsewhere both forms are read. Why: an `after`
  place cannot name an id-less sibling; an index is exact on the revision it was made for.
- **Inverses**: an insert at `i` is undone by a remove of child `i`; a remove of child `i` by an insert at `i` of the
  removed subtree; a move by the move back, from its new index to its old. Applied in order on the exact revision (a
  stale patch is refused), an index names one child. Why: the inverse restores the place, which is all the need asks.
- **A stored patch's** `at` and `parent` follow moves and renames as any op's; its indices are read as written. The
  override patch language takes both (an instance's id-less children reached by index under an addressed node).
- **The patch as a tree**: a place `:index i`, a target `:child i`, both integers.

### P2 `diff`

- **Children with no id are matched by meaning**, in order: under a parent with an id-less child, the two child lists
  are compared as sequences of keys (an id, or an id-less child's meaning hash); the fewest removes and inserts that
  keep a longest common subsequence, kept id'd children descended into, a changed id-less child a remove and an insert
  at its index. Emission keeps every index valid in order: removes from the right, then inserts and moves left to right.
  Past a bound on the sequences' product (`diff`'s option, default chosen at Gate 0) the parent is replaced, as today.
  Why: a longest common subsequence of duplicable keys has no O(n log n) form; the bound keeps `diff` linear-time in
  practice and correct always.
- **Remark-only differences** stay `remark` ops at `['children', i]`.

### P3 Change classes

- An insert or remove by index is `structural` at the made or removed node's place: its address when it has an id,
  else the parent's address with the child's index (`ClassedChange.child`). A move by index within its parent is
  `order` at the parent; to another parent `reparent`. Why: a holder rebuilds one item, not the parent.

### P4 `merge3`

- **A parent with an id-less child on either side is one key for its child list**: both sides changing that list
  (inserting, removing or moving among it) merge when the two new lists are equal, else conflict as `order` at the
  parent, ours kept. Changes inside id'd children merge by node as today. Why: indices from two sides cannot be
  placed against each other without a position transform, which `repr` does not have; a conflict is exact and no
  worse than today's two replaces.

## Rejected alternatives

- **Positions by neighbour content** (after the child whose hash is h): ambiguous among equal siblings, and a hash
  changes with the child. Rejected.
- **Synthetic ids for id-less children**: an id is meaning and moves the hash. Rejected.
- **Index transforms in `merge3`**: the gain (two writers adding to one id-less list) is real but not asked; a later
  design. Rejected for now.

## Consequences

- `schema/ops.ts` (the shapes), `patch/work.ts` (place and target by index, the inverses), `patch/language.ts`,
  `patch/override.ts`, `patch/diff.ts` (the sequence matching and the bound), `patch/classes.ts` and `schema/changes.ts`
  (an id-less made or removed child), `patch/merge.ts` (the child list as one key), `patch/ref-index.ts` (positions
  shift; refs never name an id-less child or what is under it).
- The patch conformance suite gains each op by index with its inverse, under a parent of id-less children only and of
  mixed children; diff's and merge's laws gain id-less children in their seeded generators (with a medium sweep).
- `conformance.ts`'s `repr.patch.unaddressable` case keeps its meaning for an `after` place there.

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
