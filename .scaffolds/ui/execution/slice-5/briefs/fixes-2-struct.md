# Lane FIXES-2-STRUCT: the novice pass's Struct* bugs

**Model**: fast. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/fixes-2-struct`. Beside you: FIXES-2-UI (`ui/fixes-2-ui`: `packages/ui/` only); you never edit their files.

**Why**: the novice pass (`fixes.md`, Open: "From the novice pass"), each bug reproduced by the orchestrator.

**Read first**: `.scaffolds/ui/execution/slice-5/fixes.md` (Open); Struct\*'s viewer spec (Home › Paste data, Scene's eyes, Settings › Canvas, the inspector's Visuals, Snapshots); the plugin's reporting catalog (how an error is worded for a person).

**Items**, each with a test that fails on its parent; an item marked "check" is fixed if real, else reported with how
you looked:

1. **A bad paste's message**: "this is not a structure" pasted as mmCIF says what went wrong in words a person reads
   (the format could not be read, as the catalog words a parse failure), never a JavaScript error; the details stay
   behind Show. Check the other formats and an empty paste.
2. **The Scene eyes' state and names**: each eye says whether it shows (`aria-pressed`, or a name that changes: "Hide
   …"/"Show …", as the tree spec or ui's eyes do; check which and follow it), and two rows' eyes never share a name
   (the row's parent in the name where labels repeat: "Ball & Stick, Ligand").
3. **Check: Home › Paste data's Data field** has an accessible name (its label).
4. **Check: Illumination's rows** while Illumination is off: shown disabled with the reason, as other dependent rows in
   the Canvas settings are (or as the params form offers); if the form has no such rule, report it.
5. **Check: the effect order's rows** say what the number does (a row's description: lower runs first), once.
6. **Check: the inspector's Visuals menu** clipped at the window's right edge: it flips or shifts inside the window.
7. **Check: Snapshots, empty**, shows "+ Add" twice (toolbar and body): one, as the viewer spec says.
**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\* and Seq\*) and what
changes there, the app's tests on the real part; a file grown past 800 lines is a question in the report; headers on
new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal <david.sehnal@gmail.com>`
added after the existing authors).

A real-layout item names its browser case (`pnpm -C packages/ui test:browser`, Chromium, by hand: run it and give its numbers). A size budget is never met by loading late a control's name, the focus's place or what a key does.

**Where**: a worktree on `ui/fixes-2-struct` (`.claude/worktrees/ui-fixes-2-struct`). Touches `packages/struct/viewer/src/`, `packages/struct/plugin/src/` (reporting, paste), their specs and tests. Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report), `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder `scratchpad/fixes-2-struct-lane/`, never another's. Write only in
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
