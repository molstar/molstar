# Lane SEQ-LIGANDS: ligands in the sequence band

**Model**: strong (a band setting designed over Seq\*'s ligand blocks, the menus and sessions). **Base**:
`struct-viewer` at the launch's commit or later (`git log --oneline -1` in your worktree shows it; stop otherwise).
Branch `struct/seq-ligands`. Runs alone.

**Why**: the author (2026-12-02): "we omitted one feature: showing ligands in the sequence bar! seq* supports this";
"(with the ability to turn these off from the sequence menu in the scene) etc". Today the band shows them only through
v5's Everything (`SequenceBand.everything`, `sequence.set-everything`, `packages/struct/plugin/src/features/sequence/
band.ts`, `describe.ts`): off by default, and ligands, ions, water and sugars together, a chip each. Seq\* draws
ligands as blocks after the polymers (one position, a chip, or `ligand: 'atoms'`, a block per heavy atom:
`packages/seq/core/src/structure/rows.ts`, `units.ts`) and their contacts as arcs to the residues within 4 Å
(`packages/seq/examples/src/complex/ligands.ts`, its `ligandContactRows`).

**Read first**: `AGENTS.md`; `packages/struct/AGENTS.md`; `packages/seq/AGENTS.md`; the plugin spec
`packages/struct/plugin/_spec/README.md` › Sequence (Band, its commands, the `sequence-bands` checkpoint level,
sessions); the viewer spec `packages/struct/viewer/_spec/README.md` › Sequence (the band, its menu, Scene's Sequence row
and inspector); `sequence-menu.ts`, `sequence-inspector-model.ts` and Scene's Sequence row; Seq\*'s structure rows and
the CDK2 ligands example; v5's sequence panel modes (Polymers, Everything) for fidelity.

**Items**, a commit each where they separate (the defaults below are the orchestrator's proposal to the author: keep
them unless the code shows a reason, and say so):

1. **The band's kinds**: the band setting says which non-polymer kinds it shows: ligands, ions, water, sugars
   (branched), each on or off; **ligands on by default**, the others off. Ligands drawn as Seq\*'s ligand blocks after
   their chain (a chip each; the per-atom form only if it comes cheaply, else a TODO). A command per change (one step,
   undoable; e.g. `sequence.set-kinds { structure?, kinds }`, or the existing command extended: choose and say why),
   typed with probes, failures coded. v5's Everything stays reachable (all kinds on; `sequence.set-everything` kept,
   as a run of the new setting or an alias, and its menu row) and an old session or step with `everything` read as all
   kinds on (a session test).
2. **The menus**: the band's Sequence menu and Scene's Sequence row's menu (and its inspector) each list the kinds as
   toggles (menuitemcheckbox: Ligands, Ions, Water, Sugars), the shared `@molstar/ui` patterns, keys as the others'.
   Hover and click on a ligand's chip highlight and select it in 3D as a residue's do (a test).
3. **Contacts** (Seq\*'s arcs from a ligand to its contacting residues): propose in your report whether they fit the
   band (cost, look, a toggle off by default); build only if Seq\*'s layer applies directly and cheaply, else a TODO in
   `packages/struct/TODO.md` with the reason.
4. **Specs, docs, changelog**: the plugin and viewer specs' Sequence sections; the Features docs page's Sequence lines
   if they name Everything; a `.v6/changelogs/` entry.

**Where**: the worktree `.claude/worktrees/seq-ligands` (made by the orchestrator; install it first: `pnpm install
--prefer-offline --frozen-lockfile`, `node scripts/workspace/assets.mjs`, then `npx tsc -b`). Touches
`packages/struct/plugin` (the sequence feature), `packages/struct/viewer` (the band's views, menus, Scene's Sequence
row), `packages/struct/storybook` (a story of the band with ligands), docs. Not: the engine (`packages/{core,io,model,
graphics}`), `@molstar/plugin`, Seq\*'s packages: if one needs a change, stop and report it. Headers per `AGENTS.md`.
Never `git stash`, never `git reset`, never a shell `&`, never push. Write only in your worktree and your own temporary
space. Never touch the network (the app's own local loads only).

**Look**: the band with 1TQN (local fixture, its heme and ligands) or 1CBS in the app (serve your worktree's build on
its own port through a `.claude/launch.json` entry in your worktree, never committed) and in Storybook: ligands shown
by default, each kind toggled from both menus, hover and click on a chip, light and dark; one tab, closed after.

**Checks**: `npx tsc -b`, `pnpm lint`, `pnpm format:check`, `pnpm check:workspace`; the quick and medium lanes for
`packages/struct`, `packages/seq`, `apps/struct-viewer` (`--exclude '**/*particle*/**' --exclude '**/*particle*'`);
`node .scaffolds/struct/execution/merge-checks.mjs --base struct-viewer` at the end. Sizes: a budget raised in
`budgets.json` only with the reason.

**Commit as you go** (`slice-9(seq-ligands): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`).
**Stop when** the checks are green and the look is done, or the same check failed twice after a fix, or a step is
refused by the permission system (report it; don't work around it), or an item needs a change outside the files
above.

**Report** (under 400 words): commits; the setting and commands (and why that shape); the defaults kept or changed;
the menus' rows; contacts (built or TODO, why); sessions; the look; each check's exit code; budgets raised; any rule
broken.
