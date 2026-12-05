# Lane CMD: the command menu's model, keys, tasks

**Model**: strong (the plugin's side of every command surface). **Base**: `struct-viewer` (`git reset --hard
struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/cmd`. Starts after SEL's merge. Beside you: SEQ, VOLPART.

**Why**: stage B, wave 5 ([plan](../plan.md)); [commands.md](../../../design/commands.md),
[reporting.md](../../../design/reporting.md). Rows F-CMD-1…15, 17…20, plugin part.

**Read first**: commands.md (Ids: generated commands; Keys; In the command menu; Parameter UI everywhere; Consequences);
reporting.md (Tasks, progress and cancellation; What hosts observe); ui's `commands/_spec` (§4.2 lazy commands, §6 keys,
§4.6 `onProgress` and `CommandRun.progress` as GROUP left them); the code mocks `code/api/{commands,reporting}.ts`.

**Items**, a commit at each:

1. **The menu's model**: the sentence's completions through the formats port (the target format SEL reads), the
   commands' own forms by id, groups, prefixes as a mechanism. Proof: `commands/_test/menu.test.ts`.
2. **Generated commands** (`<base>.<kind>.<key>`) through ui's lazy commands; a key naming one accepted before load
   (EC-10). Proof: tests.
3. **Keys and bindings**: the default keymap, `config.keybindings`, conflicts. Proof: tests.
4. **Tasks**: `models.tasks` from `CommandRun` and its `progress`, parent and children; `plugin.runTask`; the busy
   state; Cancel aborts the run's signal. Proof: tests.
5. **Spec sections**: commands' Keys and reporting's tasks rows. Proof: the sections.

**How**: everything through ui's manager as GROUP left it: a need past it is a drift note (`packages/ui` is not yours);
host neutral (the keymap's DOM is the viewer's); probes for generated ids (untyped) and typed ones.

**Where**: a worktree on `struct/cmd`. Touches `src/commands/menu*`, `src/features/keys/`, `src/models/tasks*`. Hot files
never touched. Never touch the network.

**Checks**: `pnpm test:unit packages/struct/plugin`; `npx tsc -b`; `pnpm lint`; `pnpm format:check`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 500 words): commits; each item with its proof; checks; drift (any ui need) and followups.
