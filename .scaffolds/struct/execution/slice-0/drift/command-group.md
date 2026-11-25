# Drift: `group` and nested runs are not on `@molstar/ui`'s `CommandManager`

**Level**: code-vs-design. **Outcome**: closed at GATE 1 (G1-5, the author, 2026-11-25, "as recommended"): (a) with
(c)'s rule, designed in commands.md (Running from a host) and plugin-context.md (Commands and undo); built as slice-1's
first lane, with G1-6's run options, before presets and loaders compose commands; ui's `commands/_spec` (4.6, 4.7) takes
its line with that lane.

**What**: commands.md (Running from a host; Consequences) says `plugin.commands` is `@molstar/ui`'s `CommandManager`
itself, with its `run` typed and `group`, and NAMES's answer (the author, "As recommended") put `group` and
`describe` on ui's manager. UI-NOW added `run` (concurrency by effect) and `describe`, not `group` (the sheet's drift
note 1 said "only `run`": wrong; commands.md and the code mock now take ui's `describe` as it is and add only
`group`): a group needs the host's checkpoint (one undo step for its runs) and a lane its own runs pass, and
today a lane run that awaits another lane run would wait forever (UI-NOW's fix round turns that into `blocked` instead of a hang).

**Where**: `packages/ui/src/commands/manager.ts`, `run-queue.ts`, `commands/_spec` sections 4.6 and 4.7;
`.scaffolds/struct/design/commands.md` (Running from a host), plugin-context.md (Commands and undo).

**Evidence**: UI-NOW's strong review (slice-0, findings row): "a command that runs another lane command deadlocks";
presets and loaders in slice-1 are the first callers that compose commands.

**Options**: (a) `group(label, fn, hooks)` on ui's manager now: a lane token that runs started inside the holder's turn
pass (they run inline, not queued), the checkpoint as a host hook (`begin`, `commit`, `rollback`), one outcome for the
group; (b) `group` stays Struct\*'s layer over ui's manager (a wrapper, which review 1 dropped); (c) nested runs only
inside `group`, every other nested lane run refused.

**Recommendation**: (a) with (c)'s rule: a design line in commands.md and ui's `commands/_spec`, built as a small lane of
slice-0's fix point (or slice-1's first stage, before any command composes another), since slice-1's presets need it.
