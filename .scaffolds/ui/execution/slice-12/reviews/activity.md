# Review: ui slice-12 (activity, scale bar)

**Verdict: build with changes.** D3's yield is wrong as placed, and matching by `values` fails on the commands the slice exists for. Read only; nothing was run. V = verified in code, I = inferred. Paths under `packages/`; `mgr` = `ui/core/src/commands/manager.ts`.

## Findings, by severity

**1. The yield breaks a relied-on invariant and covers far too much (V).** `struct/plugin/src/models/tasks.ts:178-190` pairs a task with its ui run because "the manager calls a command right after its run turns `running`". With a frame between, a script's run of the same beside-lane command claims the waiting person's run id, and the pill's Cancel aborts the wrong run. "Every command a person ran" also includes each send of a drag (`edit-through.ts:155`), the export preview (`export-model.ts:455`), and full screen, XR and camera steps, which commands §4.7 says "start at once".
*Change:* only a `commit` or `output` run made by a press (`press`, a menu pick, a key) yields. It joins the queue at once as **`queued`**; its turn comes after the paint. `#execute` already has that path (`waitTurn`, abort, `when` asked again). A transaction's first send waits for the same paint, once; its later sends do not. A yield before `#queue.add` would hide the run in the very frame it must paint.

**2. The yield can hang the lane (I).** `requestAnimationFrame` does not fire in a hidden tab, and runs before the paint, so one is not enough. The manager is DOM-free.
*Change:* a port, `CommandManagerOptions.painted?(): Promise<void>`. Absent (Node, headless): no yield. The page's: a frame, then a task, raced with about 100 ms; at once when `document.hidden`. Tests on fake timers would otherwise stall (27 files in ui, struct and extensions use them and also press, click or run).

**3. "The same run" by a subset of values matches wrongly (V).**
- *False:* `{ command: 'export.image' }` matches the quiet preview's runs, so Download spins as the camera moves. A density eye on `{ structure }` matches `volume.set-streaming { structure, radius }`, so a radius drag makes it inert.
- *Missed:* `scene.set-visibility` takes `{ node, visible }` (`features/scene/index.ts:96`). Once the eye stands at the asked-for value its next values are the opposite, and the waiting look goes.
- The manager's `#goesOn` compares whole completed args, so a part would refuse what the manager would queue.
- A form's run has no `args` (`run-queue.ts:52`).

*Change:* two rules. **Inert** = the manager's `#goesOn`, exposed. **Shown as working** = a subset on keys the action names (`about: ['node']`), quiet and gesture runs left out.

**4. "Stands at what was asked" has no source (V).** `Activity` has no asked-for value, so a second control cannot show it. `Transactions` already does this, with rollback and a reason: the inspector's eye uses it (`scene-inspector.ts:562`), the tree's does not (`scene-tree.ts:691`). The draft never names it, and the plan puts "optimistic updates" **out**.
*Change:* name it. Where a model has an overlay the switch reads it; elsewhere the run carries `asked?: boolean`, from the command's `on` at the press. Strike the "Out".

**5. Inert switches take back what works (V).** A second `begin` on a key starts from the first's value (`transactions.ts:271`), so on-then-off works today in the inspector. Under D3 the eye is dead until the load ends, and a tree row has no Cancel.
*Change:* a switch on its way takes the opposite press: cancel, or queue the reverse where it cannot stop. Say that inertness ends with the work and only the drawing lasts 400 ms; else a 160 ms Undo blocks the next until 550 ms.

**6. A second press: three answers (V).** The table says "does nothing", the plan "says why", commands §7 "beside the lane each press runs (a step of the camera, twice)".
*Change:* beside-lane commands are never inert; a refused lane press is said, as now. Add commands §4.7, §7 and action §3 to "In the specs".

**7. Not all of `Activity` derives from `runs` (V).** `loading`: `viewer.run` on a stub awaits `#load` before `#queue.add` and is not in `#pressed`, so a lazy extension's first press shows nothing. `failed`: `runs` drops the entry, and `outcomes` tells only a person's runs.
*Change:* the entry joins before the load, as `loading`. Drop `failed`; D4's `ContentState` keeps it.

**8. Cancel has three owners (V).** `Activity`, `ActionNow` and `ContentState`, beside the task pill. "Absent when it cannot stop" is unknowable in ui: `cancellable` is Struct\*'s, stripped at `adapter.ts:108`. Which of several matching runs stops is not said.
*Change:* `cancellable` on ui's `CommandDefinition` and `CommandRun`; `manager.cancel(id)` the only way to stop; no `cancel` on `ActionNow`. Honouring the signal stays the command's.

**9. Some parts take no action (V).** `Switch` and `SwitchRow` take `on` and `onChange(): void`; `Eye` is Struct\*'s. A menu closes on a choice, so "marked where it will land" has no mechanism.
*Change:* `action` on both; say who owns `Eye`; cut the menu promise to "busy if opened meanwhile".

**10. An own action's promise, tracked by the part, disagrees between two parts (I):** the rejected "awaited by the part".
*Change:* a helper over `Pending`, made once by the model, returning an action whose `busy` is a state.

**11. An export loses its scale (V).** `export/render.ts:73` draws `overlays.scale ? helper.scale : off`; with the canvas's line off on screen, Export's Scale draws nothing.
*Change:* the export makes its own `on` params. "One setting for both" contradicts Export's own toggle (`export-model.ts:118`): say which goes, and what a stored device `scale: on` becomes, or both bars draw. "Under 60 px of room" needs a width the props lack.

## Wrong claims

- "`LoadOnce` has one user": four places make one; one only in Struct\*'s viewer.
- "`press`'s refusal of a duplicate": lane commands only, not `history`.
- Scale bar D2: `formatLength` and `worldPerPixel` are already exported; only `niceValue` moves.

## A simpler design

```ts
interface CommandRun { /* + */ args; cancellable; asked?; quiet?; status: 'loading' | 'queued' | 'running' }
manager.activity(action: CommandAction & { about?: string[] }): ReadonlyState<CommandRun | undefined>;
ActionNow: + busy?, progress?
```

No `Activity` type, no cancel closures. It loses a failure kept by the manager.

## Gate 0

1. As drafted: **disagree**; findings 1 to 8 first.
2. Next frame, 150 and 400 ms: **agree**, for pressed lane runs.
3. Nothing on a second press: **agree for buttons, disagree for switches and eyes**.
4. Scale bar: **agree**, with 11 settled.

## Buildable?

- Split ACTIVITY: the manager first, then parts and timing.
- "Changes in the frame after its press; a test per part" cannot be checked in jsdom. In Node, per part: the look is set while a fake `painted` is pending and `run` not yet called. One browser case for the paint; that tier is not in CI.
- "+0.5 kB gzipped" has no gate: `sizes.mjs` bounds minified size.
- N70 has no design: the owner is the root with the last press or focus, none at the start, so two viewers never both answer.
