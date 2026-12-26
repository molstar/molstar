# `followsDecorators` read (core state, MVS primitives)

How: `state.ts` read against `_spec/`; Node probes with small transformers (the same one with and without the flag); the
random test compares today's `state.ts` with a copy that lacks the flag's lines (not with HEAD's file); headless Chrome
on the parts bundle. Probes: scratchpad `code-review-parts/` (`src/st1.ts`, `a1`–`a3.mjs`).

## To mend

1. **The named node deleted while a dependent stays: the whole update throws, and the dependent is stale for good.** S
   with a decorator D, P follows S. S goes and P stays (P names S by `getDependencies`; or by `dependsOn`, with a tree
   set that lacks S): `Cannot depend on a non-existent transform.` out of the update, P `ok` with its old object, and
   when S is made again (5) P still says 11. Without the flag, or with it and no decorator: P alone is in error
   (`Unresolved dependency.`). That breaks dependencies.md §3. Why: P was linked to D, so `unlinkCell` makes it wait for
   D; `linkedRefs` then gives S (not in the tree, no children), for which `relinkCells` finds no waiter, and throws.
   Mend: a flagged orphan whose named ref left the tree waits for that ref. **Not reached by MVS now**: its primitives
   use `dependsOn`, removal takes them along, and a document that drops the structure says "Structure with ref 'two' not
   found" and recovers when it is back.
2. **A cancel or a failure of the move becomes a second error.** The last decorator aborted: the abort is not logged (as
   meant), but P fails with `Unresolved dependency.`, which is. Before, P kept its object. In Chrome I could not get an
   abort to land inside the update (0, 1, 3 ms: each move completed), so this is from Node only.
3. **A decorator that is Null reaches `apply` as a copy**, so `dep === StateObject.Null` is false and `data` is
   undefined. Give Null itself.

## Small, or by design

4. While the handles are dragged only the structure moves (a preview, no state): the line and its value stay at the old
   place until release, then jump. Not the flag's doing; a drag of a measured structure shows it.
5. A decorator that depends on a follower of the node it decorates was fine and is now a cycle, thrown (`P -> D1 -> P`).
   No transformer of ours does it; a line for the spec.
6. S Null with a decorator under it: P is in error; without the flag it was given Null. Mends itself when S is back.
7. The spec's "as the node's children are" is not exact: with two sibling decorators the last is followed, while
   `getDecoratorRoot` (where `apply` puts a child) stays at the node.

## Holds

- **No flagged transformer**: 6,000 random updates (insert, update, delete, trees set back, Null, failures; 59,668
  events): results, order, events and the 21 throws identical to the copy without the lines. 5,000 cells: one update
  0.016 ms, an insert 0.013, the same tree 2.0, all as without. A hover makes no reconcile, so nothing is added there.
- **With it** (Node): inserted, chained (3), put between, reordered, deleted with its subtree, failed and mended, two
  followers on one, a follower under what it follows, a ghost decorator, edits of all three in one update, a snapshot
  opened, undo, a reverted transaction. A follower is evaluated once an update.
- **Snapshots**: the flag is the transformer's; nothing is written, so the format is the same both ways. By reading and
  by a snapshot of this branch; I opened no file written by 5.x.
- **Chrome**, line and `describe()` together: a drag of the handles (30 → 30.66 Å on release), `structure.transform`,
  reset, superposition (0 Å), undo and redo of each, the structure removed and undone, the document written again and
  reordered, a state snapshot set back. A whole session file was not saved and opened.
- **Cost of a move, median**: small file 0.5 ms with no line, 0.8 with one, 3.2 with 20 nodes; 2OCJ 0.5, 0.7, and 3.1
  with 50 lines in one node. By commands one after another; a document's own animation was not played.
- Isolated cells: the state has no such flag; not tested.

## The mend read again (2026-12-25)

Node: the first read's cases again, and 51,822 random updates with the flag (insert, update, delete, trees set back,
Null, throw, abort), each state compared with a new one made from the same tree.

- **1, 2, 3 and 6 are mended.** The named node deleted while a follower stays: the follower alone is in error; the node
  back (made again, or by undo): right again, its decorators too. A last decorator that throws or is aborted: the
  follower has what is before it, with no message of its own; Null is Null itself; deleted: what is before it. Two
  followers, a decorator and a follower in one tree (the follower first too), a follower moved to a node that comes with
  its decorator, a node made with its decorator below what was Null or failed: all right.
- **No flagged transformer: as before.** 6,000 random updates: results, order, events and throws the same as HEAD's
  `state.ts` and as today's without the flag's lines. Times: no difference beyond the noise.
- **Open, older than the flag: a dependent of a dependent is not evaluated again.** S updated: P, which depends on it,
  is; Q, which depends on P, keeps its old value. HEAD does the same. With the flag there are more ways into it: a
  decorator on S now makes Q stale as well, and what follows a node (or a decorator) that is itself evaluated as a
  dependent is stale.
- **Small, older too**: a decorator inserted under a failed one is made from what is before the failure, so the follower
  follows it; the same tree opened anew leaves it `pending`, and the follower has the node.

## Dependents of dependents (2026-12-25)

- **Mended**: 277,133 random updates with chains (in place, unchanged, Null, throw, abort, trees set back, reverted transactions), each against a fresh state and HEAD: no throw HEAD hasn't; wrong values 249 against HEAD's 1,140. Without chains (69,521 updates): values, throws, evaluations, events the same as HEAD's.
- **Open, wider than §4 says: one edit is enough.** S updated, with A below it depending on B, also below it and later in the tree: A keeps the value of the old B (6 of the 277,133; HEAD too). It is the same exception, by one node edited; a reverted transaction of two edits is left with a wrong value in the same way (8).
- **Twice, or worse than HEAD, rare**: 92 updates evaluate a cell twice where HEAD does not (91 of several edits or a tree set back, 1 of one edit): `S > D`, follower P of S with a new child, all in one update. One update of several edits is wrong where HEAD is right (`fol` of a decorator inserted under a follower in the same update).
- **Time**, median: 10,000 leaves 0.08 ms (HEAD 0.12), with a chain of 3 0.20 ms; a chain of 2,000 13 ms, 18 ms in reverse order; 3,000 on one dependent 31 ms: about linear, and work HEAD left out. Not tested: an update aborted from outside while it runs (only transformers that abort).
