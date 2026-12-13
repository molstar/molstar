# repr: merge

Part of the [`repr` spec](README.md): the three-way merge.

## Merge

`merge3(base, ours, theirs, options)` in `repr/patch` (`patch/merge.ts`): three-way, by node identity.

- **Only `ok: true` has a `root`**, with `changes` the net change from ours to it (`Changes`, so a holder recompiles
  only what the merge changed; the merged apply's, `reordered` and `rewritten` included). `ok: false` has the
  `conflicts` and a `partial`. Why: a caller cannot commit a merge and ignore its conflicts by accident.
- **Keyed by node**: `diff(base, ours)` and `diff(base, theirs)`, each change keyed by the address in the base it
  touches: a set's key on its node, a remove's or replace's node, an insert's new node, a reorder's parent. `diff`
  infers no move across parents and no rename, so every address it writes stands in the base, and in the other side
  unless that side removed or replaced it or above it.
- **Changes that both apply**: to different nodes, to different keys of one node; equal changes (the same value and the
  same node by `sameRevision`, the same remark list, both removed, the same new order) once. A remove under what the
  other side removed is in it.
- **Conflicts**, each row both ways round, one a key, node or parent: `set` (a key set to two values, or set and unset);
  `remove` (any change at or under what the other removed, but a remove: a set, an unset, an insert under it, a reorder
  of its children, a replace of it or under it); `insert` (one id under one parent, other content); `replace` (any
  change under it, or another replace of it); `order` (two different new orders of the children on both sides); `remark`
  (a node's remark list is one key: two different lists for one node and path, or a list set inside a value the other
  side set or unset; a remark at or under what the other removed is a `remove` conflict). `move` is reserved for a merge
  of written patches: `diff` gives no move across parents and no rename, so `merge3` never gives one. `at` is in the
  base, but for `invalid`; `ours` and `theirs` the ops of the two diffs, in their order.
- **Orders are compared as orders**, so the result never depends on which child `diff` chose to move: per parent, the
  children on both sides: kept from the base, or inserted on both with equal content. One side's new order of the kept
  children is taken, the same one once; two different ones, or a node both inserted placed two ways, conflict and ours
  is kept. Why: the merge is then symmetric up to the order of siblings one side alone inserted.
- **Child lists**: a parent with a child without an id in the base, ours or theirs is one key for its child list: every
  insert, remove and move under it (with or without an id) and every `remark` at `['children', i…]` below it. The two
  sides' lists are equal when their keys (ids, meaning hashes) and the remarks of their children without ids are: merged
  once. One side alone changed the list: its list ops in diff order, then its remarks (the other side's list is the
  base's, so their indices stand). Both changed it, unequally: one `order` conflict at the parent, ours kept, `ours` and
  `theirs` their list ops and those remarks; a child with an id both inserted there is in it (never an `insert`
  conflict), and a remark of a child without an id against a list change on the other side conflicts so too. When
  neither side made, removed or moved a child there, only remarks changed: they name the same children on all three, so
  each node's remark list is one key, as anywhere. A child with an id one side removes from a list is a remove of that
  node (a change of the other side at or under it conflicts as `remove`); changes inside children with ids merge by
  node. A list op in a conflict takes its whole list with it. Why: indices from two sides cannot be placed against each
  other without a position transform, which `repr` does not have; a conflict is exact and no coarser than two replaces
  of the parent.
- **Placement**: a child only one side inserted (or kept while the other's remove of it conflicts) goes after its
  nearest predecessor on that side that still stands, else first; ours' before theirs' after one sibling. It never fails
  the merge.
- **Independence by node**: a change of theirs depends on theirs' changes that made what it names: the sibling its place
  names when theirs inserted it, and the targets of the refs it writes (by their id runs, under an insert or a replace
  of theirs; its atoms with or without a language, its string refs with one; every run of a ref, those of the addresses
  nested in its forms too). A stored patch's refs make none: they name nodes of its own dry run, and link integrity
  judges them. A change whose dependency is in a conflict is left out with it, listed in that conflict's `theirs`. Other
  changes to one node do not make a dependency (two keys of one node both apply).
- **Theirs as one patch on ours**, under the options (`applyPatch` with `maxOps` unbounded): removes, replaces, sets and
  unsets as they are, then per parent the merged child order by the fewest moves that keep the longest run, as `diff`
  emits them. So normalization, link integrity and the validators judge the merged root against ours: a ref of ours to
  what theirs removed, or two links making a cycle, are refused there. Nothing to apply gives ours, the same object.
- **`partial`** is ours with every change of theirs independent of every conflict, applied the same way; when that is
  refused, ours. **`invalid`**: the merged root refused, `at` the address of the first error in the merged root (or
  `[]`), `ours` empty, `theirs` every change left out, `issues` the refusal's; `partial` ours.
- **Issues**: the apply's warnings (dangling refs kept under `allowDangling`), and without a language
  `repr.patch.unvalidated` (an info): nothing was normalized or validated, and only atoms were rewritten.
- **Columns as keys**: `diff` writes a changed column as a whole `set` (never a `set-rows`), so `merge3` sees one key:
  two different writes of a column conflict as any `set`, even on disjoint rows. Why: a column is one value to `diff`,
  so one key to merge.
- **Rebase**: a stale patch `p` made on `base` is `merge3(base, current, applyPatch(base, p, options).root, options)`,
  the same options on both, so `p`'s moves rewrite refs as they would have. The host's opt-in; `repr` has no helper.
