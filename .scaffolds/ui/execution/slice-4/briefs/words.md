# Lane WORDS: the specs' own words

**Model**: fast. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/words`. No lane beside you.

**Why**: slice-4's plan (`.scaffolds/ui/execution/slice-4/plan.md`), Gate 0 question 4 agreed by the authors 2026-12-06
("Yes, as recommended": the specs' examples become generic, every rule kept word for word; a rule that cannot be said
without the app word is asked, not rewritten).

**Read first**: `.scaffolds/ui/design/components.md` C14 and its Tension; `.scaffolds/ui/principles/README.md`
(app-invariant); every `_spec/README.md` under `packages/ui/src/`; `packages/ui/AGENTS.md`; `packages/ui/src/status/`
(its tests, stories and spec).

**Items** (text only: no behaviour changes, so no failing-first tests; a test whose strings change keeps every
assertion's meaning):

1. **The specs' examples generic**: every example in `packages/ui`'s specs and `AGENTS.md` that names one app's panels,
   presets, services, data or domain (a "Scene" tree, "Snapshots", a structure archive's symmetry, a preset type,
   residues, chains, a PDB id, a sequence's numbering, a simulation) becomes a generic one a third app with another
   domain would read right (layers, documents, items, a file, a selection). The rule around it stays word for word.
   A rule that cannot be said without the app word: leave it and list it as a question. List every rewrite in the
   report (file, before → after), grouped by spec.
2. **The status line's app words**: its tests, stories and spec ("Loaded 1tqn", "3 residues", `Cancel Loading 1tqn`,
   and any like them) in generic words; the assertions unchanged in meaning.
3. **A search, not a memory**: first run a search over `packages/ui/src` (specs, tests, stories, comments) for app
   and domain words (e.g. `residue|chain|atom|structure|pdb|1tqn|1cbs|mmcif|molecul|protein|ligand|sequence|
   trajectory|simulation|snapshot|Scene|preset`), report the hit counts before and after, and say for each remaining
   hit why it stays (a generic use, a real API name, a rule asked). Struct\*'s and Seq\*'s own files are out of scope.

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\* and Seq\*) and what
changes there, the app's tests on the real part; a file grown past 800 lines is a question in the report; headers on
new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal <david.sehnal@gmail.com>`
added after the existing authors).

**Where**: a worktree on `ui/words` (`.claude/worktrees/ui-words`). Touches `packages/ui/src/**/_spec/`, `packages/ui/AGENTS.md`, the status line's tests and stories (`packages/ui/src/status/`), and any other `packages/ui` test, story or comment whose example names an app's data. Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report), `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder `scratchpad/words-lane/`, never another's. Write only in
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
