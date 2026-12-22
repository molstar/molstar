# Lane ACTION: one shape for what runs

**Size**: core. **Base**: the head the orchestrator gives (CMD and INPUT merged), on `upstream/action`, in a worktree of its own.

**Goal**: a part a person presses can name a command, and then says that command's title, icon, key, state and reason, always true.

**Read first**: `.scaffolds/ui/design/independent.md`, "One shape for what runs"; `reports/ui-b` sections 1, 2 and decision 3.

**Items**, a commit each, red test first:

1. **`components/action/`**: `Action`, `ActionSource`, the reader. An id nobody registered draws nothing and warns once in
   development. A part without a source takes no command code (a size bound, or the graph check, shows it).
2. **Its users**: toolbar items and their menu rows, the context menu, the button and its row of actions, a status action, the
   action footer. The seven shapes of `ui-b` 2 become this one; `CommandButton` goes. A toolbar item may carry a count.
3. **Struct\***: its toolbar parts, menus and status name commands; keys written as text go ("Clear focus (Esc)", `M`, `mod+E`).
   Test: a key edited in Help is right in every tip.
4. A press through an action is a person's run: reported when it cannot (CMD's rule).
5. `aria-keyshortcuts` from one place.

**Files**: `packages/ui/core/src/components/`, `status/`, `commands/items`; Struct\*'s stage, views and menus; the extensions' uses.
**Checks**: touched tests; `check edit` for ui and struct; a menu's opening time; pictures of toolbars and menus.
**Rules**: the loop, Always. **Report**, under 350 words: the shape as built, each user moved, what a person sees differently,
lines gone, the changelog text.
