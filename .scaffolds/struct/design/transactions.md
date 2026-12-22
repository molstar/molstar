# Optimistic transactions

## Intent

An edit shows at once, is sent as the latest value with one send in flight, ends as one history step, and either
settles into the authoritative value with no visible change or rolls back with its reason. The optimistic value is the
UI's source of truth: every read model is committed ⊕ pending, so a value shown in two places is one value (the author,
2026-11-30). Three rules go together: transactions, stable identity under an edit, minimal engine writes.

## Decisions

- **The manager is ui's `CommandManager.transactions`** (the root reactive model every view, the plugin and an agent
  share): keyed, one open per key, latest wins with one send in flight, sends are ordinary runs (the lane serialises; no
  second lock). Why: it owns the lane, the gestures and the outcomes, and it is headless.
- **Keys are the model's identity**, one key function per area beside its read model (`cell:<ref>/<path>`,
  `density:<structure>/<channel>/<field>`); a view begins an edit through the model, which decides `live` from its
  command (one that re-makes its object sends once, at release).
- **One step per transaction**: its sends carry its own gesture, the command coalesces, and its commit ends the gesture
  (`endGesture`); a cancelled live edit puts `base` back and its group is discarded (no step).
- **Validation at commit**, never per update: an intermediate value (None mid-choice) is allowed and shown.
- **Settled** at the last send's end: the host's read models move inside its runs, so the read then holds what the
  engine made of the value (a send it left unchanged moves nothing, so waiting for a move never ended). Settle and
  rollback are one flush.
- **Undo while one is open** cancels it first, then moves. **A save waits** for the open edits before it queues.
- **The overlay is the plugin's**: the read models compose committed ⊕ pending; History, saving and agents read the
  committed value by name. The engine reads sends, so a `live: false` edit's canvas is on the committed value until
  release (question 2 of the slice's design, as recommended). History shows nothing until commit (question 3).
- **The new read models are public** as every `plugin.models.*` (question 1).
- **A form is its subject's, made once and loaded in place**; nothing that holds a control is keyed or shown by a value
  it edits; `load` leaves a path with an open transaction alone.
- **A row's control says its phase** (press, live, release, cancel); the checklist is one transaction from open to close.
- **A form's settle keeps what was sent**: the owner's next load is the read-back and may land late; only a write from
  elsewhere loaded while the row was held (neither the press's base nor one of its sends) shows at release. A rollback
  shows `committed`; a rollback of an edit that is no form row's re-reads its node. A press whose transaction ended
  ignores the rest of its frames until release (STATE, slice-5).
- **Lists iterate refs**: `For` remakes an entry when its item changes, so a list holding controls is keyed by
  identity, never by the value it edits.
- **An entity's eye rewrites only what changes**: the hidden contents are a cell state flag without a version
  (`hiddenParts`), and only the components whose target holds the content are rewritten.
- **A cell cleared below a Null object ends `ok`**, with no object (not a Null one: a dependent would read it as a
  value).

## Rejected alternatives

- A transaction per form (keys per field let two readers of one value agree, and a form's other rows stay live).
- A queue of every update (a drag at 60 Hz over a 200 ms run made a backlog of steps).
- The overlay in each view (two views of one value disagreed: Scene's channel row against the Density form).

## In the specs

| Decision                                 | Where                                                                                   |
| ---------------------------------------- | --------------------------------------------------------------------------------------- |
| The manager, keys, live, latest wins     | design-only: in `@molstar/ui`'s commands spec, section 4.8, a package outside this instance's spec keys |
| One step per transaction, `endGesture`   | plugin/commands › History › Gestures coalesce                                                    |
| Validation at commit, settled, Undo      | design-only: in `@molstar/ui`'s commands spec, section 4.8 and params spec, section 3                   |
| A save waits                             | plugin/security › Stores › A save holds no value half dragged                               |
| The overlay, keys from identity, committed | plugin/commands › Models › Overlay                                                             |
| A node's params composed                 | plugin/scene › Scene › Read a node                                                            |
| The density read model                   | plugin/loading › Streaming › plugin.models.density                                              |
| A form made once, loaded in place        | design-only: in `@molstar/ui`'s params spec, section 4                                          |
| A row's control says its phase           | design-only: in `@molstar/ui`'s params spec, section 2                                          |
| Density's rows keyed by identity         | viewer/scene › Density › Rows are keyed by identity                                           |
| Density's edits are transactions         | viewer/scene › Density › Every channel edit is a transaction                                  |
| The inspector replaced when the next is read | viewer/scene › Inspector › A pick replaces the inspector                                  |
| An entity's eye rewrites only what changes | plugin/scene › Visibility › An entity's eye rewrites only what changes                      |
| A cleared cell ends `ok`                 | design-only: in `@molstar/core`'s state spec, reconcile.md, section 5                           |
