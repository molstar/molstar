# Dependencies between cells

A transform may depend on nodes other than its ancestors (sibling-like: never on an ancestor or a descendant). Its
transformer gets their objects as `dependencies` (by ref) in `apply` and `update`, and it is evaluated again when one of
them is.

## 1. Where they come from

`StateTransform.getEffectiveDependsOn` (`transform.ts`), de-duplicated, without the node itself and the root:

1. explicit `dependsOn` (`apply(..., { dependsOn })`, `StateBuilder.To.dependsOn`);
2. `transformer.definition.getDependencies(params)`;
3. the refs of `PD.ValueRef` / `PD.DataRef` values in the params (`PD.collectRefs` over the transformer's default
   schema; without one, a structural scan for `{ ref, getValue }` values, and for `{ ref }` alone: a value has no
   `getValue` before its first evaluation, and in JSON). The default schema is `params(undefined, undefined)`, built
   once per transformer and kept (`tryGetDefaultParamDefinition`): without a source or a context it must not read
   anything that changes (a registry), and a transformer's must not depend on when it is first asked. The transforms of
   a snapshot's frames are new objects on every frame, so a cache on the transform did not hold.

**Given or in a value**: (1) and (2) are given by an author, who gets the object as an argument, so one that is missing
is an error. (3) is read by `getValue`, which throws, in words, when there is nothing: the reader decides (a color theme
draws its default), so a missing one fails neither the node nor the update. It gives the order, and the next evaluation.

Only (1) is in the tree (`tree.dependencies`): removing a node removes the nodes that name it in `dependsOn`, not those
that reach it through params.

## 2. Links

`cell.dependencies.dependsOn` and `dependentBy`: cells, both ways. A new cell is linked when cells are made
(reconcile.md §4); a scheduled cell is relinked to its transform's current set (`relinkCells`). A new dependency on a
ref that is not in the tree throws where it is given (`Cannot depend on a non-existent transform.`), and the update with
it; a deleted dependency the cell already waits for does not (§3). Cycles are checked whenever links are added
(`StateTreeCycleError`, the update throws).

**By a name** (`State.registerRefResolver`): a ref that is no node's is looked up in the resolvers' `indexNames`, one
map of names a pass (one walk of the tree, and none where no node names anything), and the link is to the node found.
The data is of the same node (`State.findRef` for both: a node of that ref, then one of that name), so what is read is
what is linked. A resolver's data for a name no node has comes with no dependency. The nodes with such a ref are kept
(`DependencyWaiters.byName`) and compared with the map in every pass: where a name is another node's now, or has become
one's or no one's, the node is a dependent in that pass (relinked, evaluated). An object given comes under the name too.

**Refused** (`DependencyWaiters.refused`): a ref in a value that is no dependency. The node alone is evaluated without
it (`getValue` throws why), the rest of the update goes on:

- found nowhere;
- the node itself, or one in its subtree;
- one that closes a cycle: of the nodes on it, from the one just linked, the first that names the next in a value. So
  which one depends on the order of the edits; it is linked in the pass that ends the cycle. A cycle of given
  dependencies only is a mistake in the edit, and throws.

`State` logs a warning when a name becomes refused, once: not each pass, nor for each node that names what nothing has.
`State.unresolvedNames` lists them. Why said: what is drawn without it looks meant.

What is evaluated again is not painted again unless its theme differs: one whose props only name its data has a
`contextHash` of that data (`external-volume`, `external-structure`).

**At the end of decorators** (`definition.followsDecorators`): a decorator inserted under a node takes its children, so
they follow it, but a dependent named the node by its ref and would keep the object before it. A transformer with the
flag is linked to the node it names and to every decorator under it (`linkedRefs`; of siblings, the last), so one added,
updated or removed evaluates it again. Read from the tree, never stored: whoever moves a node need not know what depends
on where it is. What it gets, by the named ref (`resolveDecorated`):

- the object of the last decorator that has one, a copy with the named node's tags. One that failed or was aborted has
  none, so the dependent has what is before it, with no error of its own: the failure is the decorator's;
- `StateObject.Null` itself where that decorator, or the named node, is Null;
- nothing where the named node has no object: unresolved, as without the flag. Only the named ref is waited for (§3),
  never a decorator: deleted with its decorators, the node takes its follower back when it is there again.

A decorator that depends on a follower of the node it decorates is a cycle, and the update throws: the follower would be
made of it, and it of the follower.

## 3. Waiters: a dependency with no cell

A ref in the tree can have no cell (below a Null object or an error: reconcile.md §2), and a dependency derived from
params outlives the cell it named. Then the dependent **waits** for the ref (`DependencyWaiters`, per `State`):

- it is not linked, and where it is given (§1) `resolveDependencies` reports it unresolved: the cell is in error
  (`Unresolved dependency.`);
- when a cell of that ref is made, the waiters are linked to it, and are dependents in that pass (reconcile.md §4);
- a deleted cell's dependents wait for its ref (`unlinkCell`) and are evaluated again in the same update (their objects
  were made from it), so they are in error until the ref comes back, when they are linked again;
- a waiter that stops depending on the ref (`relinkCells`) or is deleted stops waiting.

## 4. Deferral

A cell is evaluated after its dependencies when they are evaluated in the same pass, whatever the order of the roots:
`updateSubtree` defers a cell (and its subtree) while a dependency is scheduled and still `pending` (`pendingBlockers`).
Deferred cells are retried after the roots, until a round makes no progress; then the update throws
`Unresolved dependency: <ref> (waiting on: <refs>)`. Two nodes of the pass's own subtrees (reconcile.md §4) that both
have an object from before are the exception (open, below). A dependency evaluated without an object (an error, below a
Null object) does not block: the dependent evaluates, and fails alone (`Unresolved dependency.`).

**Dependents of dependents** (`addChained`): what depends on a cell in a dependent's subtree, and so on to the end, is
found with the dependents and decided in the same rounds (`updateChained`), each when all it depends on is done:

- evaluated, with its subtree, if one of its dependencies came out changed: another object, the same one updated in
  place, or none any more. The object alone does not say it (an update in place keeps it), so the pass records it
  (`changedRefs`);
- else left as it was, with no event: a cell is `pending` only once it is known to be evaluated;
- once: one inside another that is evaluated goes with it, so it waits for that one's turn, an edited node too;
- nothing below a node without an object is.

A direct dependent is evaluated whether its dependency changed or not.

No update throws because of the chain; at worst something is stale, or one node is in error, as without it:

- a mistake found while the chain is collected (a cycle, a dependency that is not in the tree) is in what the update was
  not asked to evaluate: cells and links are set back (`saveLinks`) and the pass runs without the chain;
- subtrees can need each other where no cell does (one below A depends on one below B, and the reverse), and a node can
  need one of its own subtree. When a round makes no progress, one that waits only because of the chain, or for its own
  subtree, is evaluated with what there is, an object from before or none (`updateStalled`). So is, chain or not, one
  that names in a value what waits for it: the value says it is not there, and the log does.

**Open: a dependent that comes first in the tree.** Of two nodes in the pass's own subtrees that both have an object
from before, each is evaluated in tree order, so where one depends on the other and comes first, it keeps the value made
from the old object. Two edited nodes give it, and so does a single edit above both; a reverted transaction of two edits
can leave a wrong value the same way. In random trees with chains (1 to 3 edits an update) 162 of 20,132 updates end
with a wrong value, nearly all of them this. The fix: let them wait for each other as for any other node (drop the
exception in `pendingBlockers`, `dep.obj` without `isLate`, and keep `ownRefs` and the stall rule on in every pass).
With it 3 of 22,385 are left, a node inside a direct dependent that is evaluated by itself and then with it. Not done:
it changes the order of evaluation and events for trees without chains, which listeners know.

## Decisions

- **Dependencies are links between cells, not tree edges.** The tree stays a tree (parents, order, decorators); the
  links live with the cells and are rebuilt from the transforms, so params can name dependencies.
- **A missing cell is a wait, not a throw.** A dependency below a Null object, or a deleted dependency kept by params,
  is a normal state of an interactive session: the dependent alone is in error, and recovers when the cell is back. A
  given ref that is not in the tree at all is a mistake in the edit: the update throws. One in a value may be a name of
  what is still to come, and the first drawing is not to differ from the next.
- **A dependent of a dependent is evaluated only for a change.** Its dependencies are evaluated in the pass, so whether
  they changed is known by its turn, and a chain ends where nothing changed. The direct dependents came first and are
  evaluated always: their order and events stay what listeners know.
- **Only pending dependencies defer.** A dependency that was evaluated and has no object will not get one in this pass;
  deferring for it would only fail the whole update.
