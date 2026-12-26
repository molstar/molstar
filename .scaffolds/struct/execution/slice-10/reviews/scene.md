# Review: struct slice-10 (scene rows, menus and modes)

**Verdict: build with changes.** Fix findings 1 to 7 first.
Paths: V = packages/struct/viewer/src, P = packages/struct/plugin/src, X = packages/extensions. Nothing was run. [V] verified, [I] inferred.

## Findings

**1. `tree.actions(row)` is out of reach of the canvas menu, and cannot feed a standing bar.** (scene-rows D1, menus D4)
- [V] `SceneTreeModel` is made inside `SceneView` and disposed with it (`V/views/scene/scene-view.tsx:428-448`). Menus D4 gives a volume, shape or particles "their row's actions": with Scene unmounted there is no tree.
- [V] `nodeMenu` reads plain values as the menu opens: legend's `on` (`scene-menus.ts:221`), "Add to the focus" only while focused (`scene-focus.ts:245`). An extension's `when` is a plain boolean (`V/spec.ts:219`). In a standing bar each goes stale.
- [V] `node-menu` rows are asked for nodes only (`scene-tree.ts:753-755`): Density, place, Sequence, Focus, group and section rows never get them.
- [V] Items close over one node, and `MenuRowContext.node` is single (`spec.ts:199-204`): a multi-selection would rewrite them all.
- Change: a table owned by the viewer, not the tree. Built-ins and extensions are entries of it:
```ts
interface RowActionPart { id; kinds; common?: number;            // order in the bar
  applies(on: RowsOn): boolean | ReadonlyState<boolean>;         // cheap; also decides "…"
  action(on: RowsOn): Action }                                   // ui's, its fields may be Live
interface RowsOn { plugin; rows: readonly RowRef[] }             // one today
```
  Menu, "…", bar and canvas menu filter this one table. It replaces `rowHasMenu` with no second list, and is what slice-12 PARTS wants (`core.node.*` as entries); else PARTS rewrites ACTIONS.
- Also decide who yields: a component has four built-in common actions, so an extension's never shows.

**2. "With nothing picked the tree has the whole height" (D6) reverses the author's recorded rule.**
- [V] `viewer/_spec/scene.md:212-219`: one ratio, "so it the ui doesn't move". D6 moves the divider at every pick and unpick, unsaid in Consequences and Gate 0.
- [I] A double-click low in the tree: the first click opens the inspector over the row, the second lands in it.
- Change: keep the split, or ask it at Gate 0.

**3. An "owned" membrane or symmetry node loses its parameters.** (D5; SCENE-9, in Stage 1 as "no design needed")
- [V] The Membrane row's form has four fields and says the rest are "in the membrane node's inspector" (`X/anvil/src/struct/viewer.ts:42-48`). Dropping the node's row drops color, radius factor and the others, which breaks v5 fidelity.
- [V] `owned` is filtered for root sections only (`scene-tree.ts:319`), not in Extras (`:285-286`) nor in search (`:364-379`).
- Change: move SCENE-9 to SWITCHES. The place row's body shows the node's full form (as Unit cell does); the node is hidden only while a place row claims it.

**4. The switch contract is not decided.** (D5)
- *Off means different things.* [V] The membrane's eye deletes the node and Show makes it with default looks (`X/anvil/src/struct/engine.ts:180,191`); symmetry deletes too (`engine.ts:216`); Unit cell hides and keeps (`scene-unit-cell.ts`). Off then on loses a person's opacity. Decide: off hides, "…" removes.
- *Undo while it computes.* [V] `anvil.show` is a commit and computes inside it (`plugin.ts:140,170`); history is refused while a commit runs (ui `commands/manager.ts:1007`) and other edits wait. The cure exists, `eye.first` (`V/spec.ts:279`): compute as a `read`, then a short commit. Make it every switch's rule.
- *Cancel.* [V] The checklist promises it for membrane and density; `anvil.show` uses its signal only for hide. ASYNC-15 says neither stops.
- *"Both data" is false.* [V] Symmetry's service is RCSB or PDBe by config (`X/assembly-symmetry/src/struct/engine.ts:45`), and its `first.ready` reads the loaded model (`viewer.ts:158`). `about` must be `string | (on) => string`, `first` in the stub without `ready`.
- *PAE has no eye*, only `opens` (`X/model-archive/src/struct/viewer.tsx:110`): the stub needs `opens` as well.

**5. Ending the focus on a click breaks double-click, and has no command.** (menus D7)
- [V] A binding is one command id (`P/events/bindings.ts:32`). "Clear and reset" and "toggle the focus" need new commands.
- [V] On a target the second click runs `click` again, then `dblclick` (`P/events/input.ts:347-350`). With a toggle a double-click focuses, clears, focuses again. Toggle on count 1 only.
- [V] On nothing, only the same command is skipped the second time (`bindings.ts:154`): a new `click-empty` command with `dblclick-empty: camera.reset` resets twice.
- [V] The minimal spec has Camera and no Focus feature (`P/spec-minimal.ts`), and a default binding to a missing command does nothing silently. A Focus command there costs minimal viewers their reset on an empty click.
- Change: D7 names the commands, both bindings and the minimal fallback.

**6. "Previous view undoes it" is wrong.** (menus, Tensions)
- [V] It returns the camera only. Recent and Focus again are in Scene's Focus group, which is drawn only while something is focused (`scene-focus.ts:142-143`). A stray click leaves no visible way back.
- Change: "Focus cleared · Restore" (`focus.again`), as a cleared selection has.

**7. Retiring the State tree tab: use a section, not a new "mode" mechanism.** (D7)
- [V] `view.open` already takes `section`, and Scene already listens to one (`'sequence'`, `scene-view.tsx:441`). `RetiredParts` → `{ view: 'core.tab.scene', section: 'state-tree' }` is enough.
- [V] `view.state-tree` is available when its id resolves (`V/commands.ts:188`). Through the retired map it always does, even without `state.get`: test that command instead.
- [V] A host's `overrides: { 'core.tab.state-tree': null }` becomes a warning and is dropped (`V/places.ts:142-149`): a host that removed the panel gets the toggle. Give the toggle an id and map the override.
- [V] Retired ids are resolved only for commands (`viewer.tsx:445`). `V/layout.ts` maps none; "kept layouts read" is new work.
- Lost and unsaid: the two side by side in two columns; "Open where it lives" now replaces the inspector it was pressed in, so the mode needs a Back to the row.
- `SceneViewModel` does not exist: say who holds `mode`, and State tree's kept drafts, when Scene unmounts.

**8. Two actions in the bar's table are not there today.**
- [V] A representation has no Focus (`scene-menus.ts:167-173`); a measurement has no target (`scene-tree.ts:505-513`), so its Focus and "Edit in Selection" are new.
- [V] A structure's or component's Focus acts on the *selection* when the node holds part of it (`scene-menus.ts:20-34`). A button on "Polymer" must not do that: make "Focus the selection" its own action.

**9. Right-click on volumes and shapes needs a public type changed.** [V] `scene.pick` returns atoms or nothing (`P/features/scene/pick.ts`). Its result needs a node or part.

## Plan

- MARKS waits for ui's ROW-PARTS (N69): neither plan nor index says so. ACTIONS' wait is in the index only.
- WORDS comes after ACTIONS and MENUS have written the labels: do it first.
- FIXES-FOCUS's camera fix is not small: `move()` is private to `cameraCommands` (`P/features/camera/index.ts:123`).
- "Every control is answered" is checked by hand only; extend the kind-walk test to place rows and stubs.

## Gate 0

1 agree. 2 agree, but touch then needs a way to unpick. 3 agree, with finding 4. 4 agree, with finding 7. 5 agree only with Restore and finding 5. 6 agree.
7 **disagree for now**: `SceneNode` carries no theme or color (`P/models/scene-types.ts:50-78`), so [I] each visible row needs another read; do the other kinds, then measure. 8 agree. 9 agree, moved first.
