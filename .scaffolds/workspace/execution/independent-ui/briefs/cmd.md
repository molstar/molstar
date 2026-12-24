# Lane CMD: the command core

**Size**: core. **Base**: the head the orchestrator gives (LAYERS merged), on `upstream/cmd`, in a worktree of its own.

**Goal**: any way into a command (menu, key, button, host, script) gives it the same arguments and says the same about it; one
list tells a program everything it can run.

**Read first**: `.scaffolds/ui/design/independent.md`, "The command core"; `reports/ui-b` sections 3 and "What stands in the
way of an assistant"; `packages/ui/core/src/commands/_spec/`.

**Items**, a commit each, red test first:

1. **Values** reach every command, in one place that builds arguments; `ask: false` apart from `params`. Struct\*'s hidden map
   of menu values (`struct/plugin/src/commands/menu-values.ts`, the menu model) goes.
2. **A preset** may stand by its own title alone.
3. **Ranking in tiers**: whole word, a word's start, together, scattered; score orders within a tier only, no fraction lost.
4. **`on(ctx)`**, read by the menu; Struct\*'s toggles say it.
5. **`manager.catalogue(ctx)`**: id, title, sentence, arguments as data, on, reason, listed. Making it changes no state.
6. **A person's run is always reported**, whatever started it; a host's or a script's only returns its outcome.
7. **Stubs** are the rule for parts not loaded: said in the spec, held by a test over Struct\*'s commands (found before its part
   loads). The keys table and Escape are not touched.
8. Ids of undo and redo as an option.

**Files**: `packages/ui/core/src/commands/**`, `history` for item 8, Struct\*'s commands and menu model. Not: form fields
(FIELDS), toolbars and buttons (ACTION), the find mode's view (FIND), `ParamDefinition`'s place (DOORS).
**Checks**: touched tests; `check edit` for ui and struct; the command menu's opening time against the base.
**Rules**: the loop, Always. The spec and the design's "In the specs" table in the same commits.
**Report**, under 350 words: each item with its proof, what changed for a user (the order of found commands, say), what left the
apps, the changelog text.
