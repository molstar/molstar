# Lane HELP: Help, the keys and their remapping, the canvas's bindings

**Model**: strong. **Owner**: CMDS' agent (the keymap and the command menu are yours), but it is cold, so you are a
fresh agent briefed from its record. **Base**: `struct-viewer`, in the worktree given at launch (already reset and
installed). Branch `struct/help`. Beside you: the lane named at launch.

**Why**: the slicing plan's HELP row (B, 4): Help, key remapping, canvas keys. The ui gaps it lists are several keys
per command, bindings as a table, and Help's keys by area and search. The foot's Help tab is a stand-in today
(`views.tsx`: `standIn('Help.')`). [loop.md](../loop.md) › v5's fidelity, Layout is checked.

**Read first**:
- `.scaffolds/struct/design/views.md` › Help (optional).
- `.scaffolds/struct/design/commands.md`: keys, scopes, the keymap, conflicts.
- `.scaffolds/struct/design/interaction.md`: the canvas's gestures, the bindings behavior and its `explain`.
- `.scaffolds/struct/design/packages.md`: the ui rows for HELP.
- The CMDS row in `findings.md`.
- The plugin's keymap, its keys behavior (`behavior.update` of its table), the bindings behavior and gesture behaviors' `explain`.
- ui's command menu and its key display.
- `Mocks/Help` (to retire).
- v5's help panel (`packages/plugin/ui/src/viewport/help.tsx`: the mouse and key controls, and the help sections), for fidelity.

**Items**, a commit at each, a test each that fails on the parent:

1. **Help**: the foot tab runs a Help view.
   - **Content**: the Basics (load, select, focus, commands, undo), the command keys by area and scope, and the canvas
     bindings as a table by mode.
   - **Search**: in the view's toolbar (a fill view, `ViewToolbar` over its scroll). It matches keys and the Basics
     (titles, aliases, keys as shown), using `formSearch`'s pattern or the menu's matcher, not a third matcher.
   - **Proof**: Node model and jsdom view tests.
2. **Change keys**: a mode to record a key, clear, reset, or give a key to a command, with conflicts listed first.
   - A conflict names the command that runs ("only the first that can run takes it").
   - A remap is `behavior.update` of the keys behavior's table, so it is kept like any preference, and the keymap
     follows it.
   - Several keys per command, in ui.
   - **Proof**: tests (a remap, one step, persisted; a conflict; reset).
3. **The canvas's bindings, read and never written by hand**:
   - Camera gestures come from the engine.
   - What a click does, by mode, comes from the active gesture behaviors' `explain`, never from the table alone.
   - A host's replacement behavior shows its own lines.
   - None of it is remappable here.
   - **Proof**: tests with a replaced gesture behavior.
4. **Mock retired**: `Mocks/Help` deleted. `Viewer/Help` stories: keys, a search, a conflict, remapping, the canvas
   bindings. **Specs**: the viewer's `_spec` › Help; ui's command and keys specs; views.md where it changed.
   - **Proof**: the Storybook's type check; the sections.

**How**:
- Headless first, with commands for every action.
- Reuse ui's key display and forms.
- The layout rules (`pnpm check:layout`; a labelled button at a `ViewToolbar`'s start is ghost or `sm`).
- Lazy: the view's code in a chunk loaded on first open, nothing new in the plugin's minimal spec or the app's start
  budget (4,860,000; about 4,857,000 now, so measure).
- Code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/help`. Touches:
- the viewer's Help view (a new `views/help/`, one line in `views.tsx`);
- ui's commands and keys components;
- the plugin's keymap and keys behavior, for a missing argument;
- their tests and specs;
- `Mocks/Help` and the stories.

**Rules**:
- Headers: `@author David Sehnal <david.sehnal@gmail.com>`, year range to 2026.
- Hot files are never staged: the lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`.
- Never `git stash`. No network. No browser pane. Leave nothing running.

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks), `pnpm check:layout` alone at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system.

**Report** (under 400 words):
- commits;
- each item with its proof;
- a v5 table (its help's controls → where now);
- checks;
- the changelog text;
- what to look at in the pane: search "undo", remap Undo to a free key, then to a taken one (the conflict), reset; the
  canvas table in Select mode.
