# Lane COMMANDS: the command menu

**Model**: strong (ui's command menu; a command's declared metadata). **Base**: `struct-viewer` after PATTERNS' merge
(`git log --oneline -1` shows it or later; stop otherwise). Branch `struct/commands`. SELECTION and SHELL run beside
you: stay out of their files.

**Why**: slice-5's plan, stage 2 (SHELL split in two: the command menu here); Gate 1 (the author, 2026-11-30: the mocks
"fine"; a command declares a priority, "Yes, as recommended").

**Read first**: `feedback.md` › The command menu (every entry, its shots) and › Categories › The shell; the mock
`CommandForm` (`command-form--form`, `--results-list`: named chips, defaults inline, extras under Options; its
questions answered as recommended); `packages/ui`'s commands spec (§4 and the menu's sections); PATTERNS' parts
(`RowOptions`, `Expandable` concise, `keyHint`).

**Items**, a commit at each:

1. **A declared priority**: a command declares its priority; while nothing is loaded, loading comes first (Download
   structure, Open files, …); ranked by priority and the plugin's state.
2. **Aliases**: a command declares aliases ("fetch", "load", "open" find Download structure).
3. **Enter runs from any field**, focus kept (Download structure's form lost focus and ran nothing).
4. **The form** as mocked: each chip names its param; the defaults (the few a person sets) inline, the extras under
   Options (the concise expander).
5. **The data commands described**: each Download result with a short description of what it loads; their names
   reviewed (Download, Download density, Download file, Download structure, Export).
6. **Preset's preview** only after a move through the list (an arrow key or a hover), not on opening the group.
7. **"Density streaming"'s Structure field** takes a structure by name or picks from the loaded ones, not a raw ref
   (STATE's look: "1TQN" gave "No structure '1TQN'").

**How**: **two consumers** for the priority and aliases (the struct viewer's commands and an extension's); **the look
in the app** (an empty viewer: loading first; 1TQN: the form, Enter, Preset); the shared parts reused.

**Where**: a worktree at `.claude/worktrees/commands` (made by the orchestrator). Touches `packages/ui`'s command menu
and its spec, the commands' declarations in the plugin and the viewer, the extensions' commands' metadata, the
CommandForm mock. Not: ui's shell, Settings, the selection's views. Headers per `AGENTS.md`. Hot files never staged:
the lockfile, manifests, configs, `.v6/`, `.scaffolds/`, `packages/struct/TODO.md`. Never `git stash`. Write only in
your worktree and your own temporary space. Never touch the network except the app's own loads in the look.

**Checks**: as `briefs/selection.md` › Checks (the same commands; `hover.quick` not needed).

**Commit as you go** (`struct(commands): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`).
**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report it; don't work around it).

**Report** (under 600 words): commits; each item with its proof (a test red on its parent, or the look); the new
command metadata (public API); each check with its exit code and count; the changelog text; what to look at.
