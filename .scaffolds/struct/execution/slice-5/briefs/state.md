# Lane STATE: every view's edits on transactions

**Model**: strong (the transaction pattern into every view; the engine's reads). **Base**: `struct-viewer` at the
orchestrator's head after TX's merge (`git log --oneline -1` shows that merge or later; stop otherwise). Branch
`struct/state`. PATTERNS runs beside you (the look of the views and `@molstar/ui`'s parts: not the views' models).

**Why**: slice-5's plan, stage 2; Gate 1 (the author, 2026-11-30: "Yes, as recommended"); the transaction design
(`.scaffolds/struct/design/transactions.md`) and its migration steps 3–4: "after TX merges, a live edit that does not
go through the manager is a review finding" (the loop).

**Read first**: `design/transactions.md` whole and the specs it names (ui commands §4.8, params §2–4, the plugin's
Overlay); TX's tests as the examples (`packages/ui/src/commands/_test/transactions.test.ts`,
`forms/_test/params-form-transactions.test.ts`, the Density view's tests); `feedback.md` › Categories › Views › State
and edits (your bucket) and the entries it names.

**Items**, a commit at each:

1. **Clipping on transactions**: the cuts' rows keyed by ref, reading `models.clipping.cuts`; the editor's forms kept
   per cut; Depth and every slider scrub (one step, the same element); the Representations checklist one transaction
   judged at close (refused empty, rolled back with its reason). Proof: view tests red on the parent.
2. **Move on transactions**: `Show` keyed by the pose's ref, reading `models.move.poses`; Turn and Position scrub.
   `move.set` no longer drops the structure's streamed density channels (TX's find: moved and moved back, streaming on
   again, the channels gone). Proof: view and plugin tests red on the parent.
3. **Scene's inspector on transactions**: from EC-42's whole-form hold and the capture wrapper to the form's
   transactions; the pick switch without an empty frame; the eye through `models.scene.edit`; the pending wait
   (`delayed`, the status bridge's `busyAfterMs`) for a row's "loading". Proof: tests red on the parent; the look.
4. **The volume representation and Density's level drag** (`VolumeReprModel`'s `#drag/#sent/#inflight`, `#points`;
   Density's `#drag` map) as transactions.
5. **Every other live form**: the canvas card, Settings, Measure's options, the particle inspector's forms, Export's
   form. Export's Axes/Legend flicker measured first (when it comes, with the preview stopped, the canvas draws counted)
   and fixed at its cause; Legend drawn into the exported image and video.
6. **History's steps collapsed** (the first 2–3 actions, "+N more", repeats merged as "×N", the first action not
   repeating the step's title); **Scene's second click unpicks** a row; **the selection bar's Hide** says what it did in
   the toast with Undo.

**How**: **two consumers** (each view's test and a second reader of the same value); the identity rule (nothing that
holds a control keyed by a value it edits); **its performance representative**: the ui and struct-plugin `test:perf`
(the transaction step, the overlay), `hover.quick` unchanged; **the look**: drive each scrub in the app (1TQN with its
density, a cut, a move), Undo one step each.

**Where**: a worktree at `.claude/worktrees/state` (made by the orchestrator). Touches the struct viewer's view models
(Clipping, Move, Scene's inspector, Volume, the canvas card, Settings, Measure, particles, Export, History's words),
the plugin's features they call, `packages/ui`'s history view for the collapse. Out of scope: the views' look (PATTERNS).
Headers per `AGENTS.md`. Hot files never staged: the lockfile, manifests, configs, `.v6/`, `.scaffolds/` (say design
text in the report), `packages/struct/TODO.md`. Never `git stash`. Write only in your worktree and your own temporary
space. Never touch the network except the app's own loads in the look.

**Checks**: as PATTERNS' brief (`briefs/patterns.md` › Checks), plus `pnpm -C packages/struct/plugin test:perf` and
the struct `hover.quick`; the quick lane three times, one shuffled (seed recorded).

**Commit as you go**. **Stop when** the checks are green, or the same check failed twice after a fix, or a step is
refused by the permission system (report it; don't work around it).

**Report** (under 700 words): commits; each item with its proof and red run; Export's measurement and its cause; each
check with its exit code and count; the perf numbers; the changelog text; what to look at.
