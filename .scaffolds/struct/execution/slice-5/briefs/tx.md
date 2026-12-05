# Lane TX: optimistic transactions, the UI's source of truth

**Model**: strong (a shared pattern every view uses, the plugin's read models, a core state fix). **Base**:
`struct-viewer` at the orchestrator's head (`git log --oneline -1` shows the slice-5 plan's commit or later; stop
otherwise). Branch `struct/tx`. MOCKS runs beside you (stories only: no file of yours).

**Why**: slice-5's plan, stage 1. The author, 2026-11-30: "some concept of an 'optimistic transaction' which we use
consistently across the entire app where appropriate … combined with 'transaction manager' on the root reactive
model"; "the 'optimistic part' should become the source of truth for the entire UI"; "start with implementing the
transaction pattern (prolly as part of packages/ui)". The design's six questions answered ("yes, answer the questions
as recommended"); its three new ones (§10) start on the plan's recommendations: the three new models public as every
`plugin.models.*`, a `live: false` edit's canvas on the committed value until release, History silent until commit.

**Read first**: `.scaffolds/struct/execution/slice-5/design-transactions.md` whole (your design: follow it, and raise
any claim the code contradicts); `feedback.md` › Anywhere else › "Every edit, an optimistic transaction" and Volume and
density; the specs §9 of the design names; `packages/ui/src/dom/_spec/README.md` §5 (why a value-keyed `For` remounts);
`packages/struct/AGENTS.md` (the perf tier).

**Items**, a commit at each (the design's §9 steps 1–2, Density from step 3):

1. **ui's transactions**: `transactions.ts` on `CommandManager` (begin/update/commit/cancel/edit, keyed latest-wins
   with one send in flight, `state`/`under`/`pending`/`failures`, rollback with the reason), `endGesture` and the
   struct runner's hook, `latestWins` moved in. Proof: the design's §8 quick tests (a drag of 60 updates: sends
   `[v1, v60]`, one History step; failure rolls back in one flush; settle tells nothing; Undo during an open drag
   cancels then undoes), red on the parent where they replace behaviour.
2. **Forms**: `ParamsFormModel`'s phases and per-path hold (`load` skips open paths, `keepSame` moved in), the range
   field's begin/commit (pointer and keyboard, cancel on `pointercancel`/Escape/scope end), the checklist's
   transaction (validated at close). Proof: params tests (a scrub keeps the same input element through N moves; the
   checklist's None mid-choice allowed, refused at close), red on the parent.
3. **Core state**: a cleared cell's status reset (no subtree left `pending`; the design §6, reconcile.md §5); the
   hidden contents flag without a version (tree.md "State flags without versions"). Proof: core state tests (red).
4. **The plugin's overlay**: committed ⊕ pending in the read models (§4.7: `composeCell` for the scene nodes and
   `scene.read-node`, the looks and layers, the canvas look; `models.density`, `models.clipping.cuts`,
   `models.move.poses` with their read commands returning them), keys from each model's identity, `committed(…)`,
   saving after `idle()`, `contents.set-visibility`'s minimal rewrite with the hidden flag, `coalesce` on
   `volume.set-streaming`. Proof: the plugin's tests: a second, unrelated reader sees each dragged value and the
   rolled-back one; hiding the heme's entity leaves no row `pending` and the Ligand's representation named (1TQN
   fixture or the closest small one), red on the parent.
5. **Density on it** (the proof in the app): the channel rows keyed by name, the forms kept per channel and loaded in
   place, the inspector switch without an empty frame (§5.3). Proof: the viewer's Density tests (a scrub through N
   moves keeps its element, one History step, Scene's channel row follows the drag), red on the parent; the look:
   1TQN with its density, a level and opacity scrubbed, the channel row's "σ" following, Undo one step.
6. **The design into `design/transactions.md` and the specs** §9 names (rules, not history; the design file's `## In
   the specs` table). Proof: the specs' sections, `designs-in-specs` and `no-design-citations` green.

**How**:
- **two consumers**: the manager tested through a form and through a non-form edit (the scene eye) in one test;
- **minimal code**: reuse core's `KeyedState`, `batch`, `derive`, `keepSame`; the history runner's gestures (EC-134);
  never a second serialisation beside the command lane;
- **its performance representative**: ui `test:perf` `transactions.quick.ts` (an update step: a small constant; 0 B
  with no key open), and the struct `hover.quick` unchanged;
- **headless**: the manager and the overlay need no DOM (the plugin's tests run in Node);
- **identity**: no `For … by` or `Show` keyed by a value its control edits, in what you touch.

**Where**: a worktree at `.claude/worktrees/tx` (made and installed by the orchestrator). Touches `packages/ui`
(commands, forms, params components, history), `packages/core/src/state`, `packages/struct/plugin` (models, features
scene/volume/clipping/move, runner), `packages/struct/viewer` (Density's view and the scene inspector's pick only).
Out of scope: Clipping's, Move's and the other views' adoption (stage 2's STATE), the engine's graphics. Headers per
`AGENTS.md` (`@author David Sehnal <david.sehnal@gmail.com>`, years to 2026). Hot files never staged: the lockfile,
manifests, configs, `.v6/`, `packages/struct/TODO.md`, `.scaffolds/` except item 6's `design/transactions.md` (say
any other design text in the report). A change past a public API's shape: ask in the report. Never `git stash`. Write
only in your worktree and your own temporary space. Never touch the network except the app's own loads in the look.

**Checks**, each its own command, green only on exit 0 with a non-zero test count, every test run with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/ui packages/core/src/state packages/struct packages/extensions packages/plugin apps/struct-viewer`;
`pnpm test:medium packages/ui packages/struct` (alone); `npx tsc -b`; `npx tsc -p packages/struct/storybook/tsconfig.json`;
`pnpm lint`; `pnpm format:check`; `pnpm check:workspace`; `pnpm -C packages/ui test:perf`; the struct `hover.quick`;
`pnpm -C apps/struct-viewer build`; `pnpm check:layout --filter struct-viewer-volume` and the Scene stories;
`node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/struct`. Perf on a quiet machine (`uptime` under
3), the load said. A lane that touches module-level state runs its quick lane three times, one shuffled (seed recorded).

**Commit as you go**: each item committed before the next.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 700 words): commits; each item with its proof and its red run; each check with its exit code and
count; the perf numbers before and after; where the code contradicted the design; the changelog text (`.v6/changelogs/`
is the orchestrator's); what to look at in the app.
