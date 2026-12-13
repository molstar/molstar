# Lane ADOPT: Struct\* takes the cascading eye and the changed mark; Molecular Surface's Size row

**Model**: fast. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/adopt`. Beside you: PASSES (`ui/passes`:
Struct\*'s canvas look and Canvas card, `packages/struct/plugin/src/features/canvas/`, `views/looks/`); you never edit
their files.

**Why**: the last slice built `cascadeShown` (a parent's eye read from its children's) and `ShellModel.markChanged` (a
view changed out of sight marked on its button) with no adopter; the novice pass found Struct\*'s parent eye reading
wrong beside its children's. The authors: Molecular Surface's quick Size row is its wireframe's line width, idle while
only its mesh draws: hidden then.

**Read first**: the tree spec (`cascadeShown`, its section on a cascading eye); the shell spec § 3.2 (a changed view's
mark); Struct\*'s viewer spec (Scene, its eyes; the views and the shell; the inspector's quick section); `views/scene/`
(`scene-view.tsx`, `scene-eye.tsx`, `scene-inspector.ts`); `packages/struct/TODO.md` (the novice pass's notes).

**Items**, each with a test that fails on its parent (say which pins what stands); an item marked "check" is fixed if real,
else reported with how you looked. First, a before-test of what each item changes (the eyes as they read now, the rail
buttons, the quick section), passing on the parent:

1. **The scene's eyes on `cascadeShown`**: a parent's eye reads shown, hidden or mixed from its children's as the tree
   spec says; a press on a parent's eye shows or hides all its children as the spec says, one undo step; a child
   shown alone under a hidden parent as the spec says. List what changes against the before-test.
2. **The views on `markChanged`**: a view whose content changes while it is not shown gets the mark: the log on a
   warning or error, the snapshots on one added from elsewhere (a command, a load), the state tree on a failed cell;
   check each against the viewer spec (a view whose spec says otherwise is reported, not marked). Never on a change the
   person made in that view. A browser case (real layout, `pnpm -C packages/ui test:browser` or Struct\*'s own if it
   has one; else say so): the mark drawn on a rail button at 1440 and 800.
3. **Molecular Surface's quick Size row** hidden while only its mesh draws (its wireframe off), shown when the
   wireframe draws; the full form unchanged; the type switch and its undo as they behave now (their tests green).

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\* and Seq\*) and what
changes there, the app's tests on the real part; a file grown past 800 lines is a question in the report; headers on
new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal <david.sehnal@gmail.com>`
added after the existing authors).

A real-layout item names its browser case (`pnpm -C packages/ui test:browser`, Chromium, by hand: run it and give its numbers). A size budget is never met by loading late a control's name, the focus's place or what a key does.

**Where**: a worktree on `ui/adopt` (`.claude/worktrees/ui-adopt`). Touches `packages/struct/viewer/src/` (the scene view and its eyes, the scene inspector's quick section, the views' registration with the shell), its spec and stories; `packages/ui` only to read. Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report), `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder `scratchpad/adopt-lane/`, never another's. Write only in
your worktree. Never touch the network. Never start Storybook, a dev server or any server. Never use `git stash`. Never merge another branch into yours. Code, comments,
tests and specs never cite the scaffold (no `.scaffolds/` path, no design file or item names like "C2", no lane or
slice names).

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start; every perf or size row past its baseline named in the report:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
pnpm -C packages/ui styles:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
node scripts/workspace/check.mjs
pnpm -C packages/ui test:perf
pnpm -C packages/ui size
```

**Commit as you go**: one commit an item (`git commit -- <paths>`), messages `@molstar/ui: …`, the trailer
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` in its own paragraph at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 450 words): commits; each item with its proof and how its test failed on the parent (or that
it pins what stands); each check with its exit code and test count; every size and perf row; every composition site of a
changed part and what changes there; export entries needed; the changelog text.
