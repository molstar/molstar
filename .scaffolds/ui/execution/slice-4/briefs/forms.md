# Lane FORMS: named fields; a narrow segmented strip

**Model**: fast. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/forms`. Beside you: TREE (`ui/tree`: `components/tree/`, `dom/`) and PLAYBACK (`ui/playback`: `components/playback/`); you never edit their folders.

**Why**: slice-4's plan (`.scaffolds/ui/execution/slice-4/plan.md`), Gate 0 and GATE 1 agreed by the authors 2026-12-06
("Yes, as recommended").

**Read first**: `.scaffolds/ui/design/components.md` C6, C8 (Decision, Defaults, In the specs); `components/params/`
(`params-rows.tsx`, `params-fields.tsx`, `number-field.tsx`, `params-form.tsx`, its spec); `components/segmented/`
(`segmented.tsx`, `fits.ts`); the styles spec § 10.

**Items**, each with a test that fails on its parent (a test of what already stands passes on the parent and is your
first commit; say which is which):

1. **C6 every control named**: each typed field's control is named by its row's label (`aria-labelledby` the label's
   id; a slider and its text field both). First pin what is named now; then a test that builds a form with one field
   of every editor kind and asks every control for its accessible name (none empty, each its row's label).
2. **C8 `Segmented` narrow**: a labelled strip's label goes above it below its names' width (a container query on the
   strip's own width), never beside; below the width of its segments it falls back to a `Select` (`segmentedFits`
   reads the container, not only the names). A story at three widths; tests for both thresholds.
   Search Struct\*'s and Seq\*'s composition sites of `ParamsForm` and `Segmented` and list what changes there.

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\* and Seq\*) and what
changes there, the app's tests on the real part; a file grown past 800 lines is a question in the report; headers on
new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal <david.sehnal@gmail.com>`
added after the existing authors).

**Where**: a worktree on `ui/forms` (`.claude/worktrees/ui-forms`). Touches `packages/ui/src/components/params/`, `components/segmented/`. Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report), `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder `scratchpad/forms-lane/`, never another's. Write only in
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
