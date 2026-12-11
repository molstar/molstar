# Every lane of slice-7: the common rules

Read with your own brief; together they are your whole context.

**Base**: the orchestrator's branch at the head your worktree was made at (`git log --oneline -1` in your worktree
shows it). Your branch is `ui7/<lane>`; commit on it as you go (`git commit -- <your paths>`), never merge another
branch into it, never push, never `git stash`.

**Read first, always**: the root `AGENTS.md` (rules for every change, tests' three lanes), `packages/ui/AGENTS.md`, and
the design sections your brief names (`.scaffolds/ui/design/shell.md` or `components.md`): they are agreed, build them
as written. An API the design does not name, or one the code cannot hold: stop that item and say so in your report.

**The authors' rule over all of it** (2026-12-11): views, placements and runtime modules are configurable and composed
by the app, each with one default; shared state (selection, hover, history, the address) is never configurable; a
module adds its controls only when it loads (nothing greyed for a module not loaded).

**How**:
- **Invariant from the app layer**: no app's concepts, words, defaults or modes in `packages/ui`; a name must read
  right in a third app with a different domain. Never name the app that asked for a need, nor write the word "prism".
- **What stands is tested first**: extending a built part, commit a test of what stands first (passing on the parent).
  Every new test is shown failing without its fix (say how in the report).
- **Every new behaviour has a story** (`_stories/`) **and a jsdom test** (`_test/`, `// @vitest-environment jsdom`).
  Keys tested; a part that removes the focused element says where the focus goes and its test reads
  `document.activeElement` after a keyboard press.
- **Specs in the same commit**: each item's rule in the `_spec` section your brief names, as a bold lead whose words
  start with the pointer given (the scaffold's `designs-in-specs` check matches the pointer's last part against a
  heading or bold lead, by its start). Terse: a rule and its reason. Specs, code, comments, tests and stories never
  cite `.scaffolds/` (no path, no design file, no D/C/L/S/U ids, no lane or slice names).
- **Apps stay green**: a change to a part Struct\* or Seq\* composes lists every composition site (a search in
  `packages/struct`, `apps/struct-viewer`, `packages/seq`, `packages/extensions`) and moves those callers in the same
  commit, touching nothing else of theirs. Their behaviour unchanged unless the design says.
- **Headers**: every new file the Mol\* copyright header (`Copyright (c) 2026 mol* contributors, licensed under MIT,
  See LICENSE file for more info.` as neighbouring files) with `@author David Sehnal <david.sehnal@gmail.com>`; a
  modified file gets that author line added after the existing ones if absent and its year range ending 2026.
- **Every class defined** (`pnpm -C packages/ui styles:check`); a look correction takes the narrowest token.
- **Size**: the budgets in your brief; never met by loading late a control's name, the focus's place or a key.
- A file grown past 800 lines is a question in the report, not a split you invent.

**Never touch**: `pnpm-lock.yaml`, any `package.json` (name an export you need in the report), 
`scripts/workspace/inventory.json`, `.v6/`, `.scaffolds/` (the orchestrator's), `CHANGELOG.md`, files another lane owns
(your brief names who runs beside you). Never touch the network; never start Storybook, a dev server or any server.
Temporary files in your own scratchpad, never in the repo.

**Checks**, from your worktree's root, each green on exit 0 with a non-zero test count (`npx tsc -b` may take
minutes the first time):

```sh
npx tsc -b
pnpm lint
pnpm format:check
pnpm test:unit <the folders you touch> --maxWorkers=2   # the orchestrator runs the full lanes at the merge (memory)
pnpm -C packages/ui styles:check
pnpm -C packages/ui size
```

`pnpm test:medium` where your brief says. Known on the base: Seq\*'s viewer size rows fail (not yours: name them).

**Report** (your final message, short): the commits (hash and subject), each item ✓ with its proof (test names, spec
lead) or ✗ with why, the size rows before and after, the composition sites changed, the stories added (their titles),
questions for the author.
