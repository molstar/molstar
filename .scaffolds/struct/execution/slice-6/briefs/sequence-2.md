# Lane SEQUENCE-2: the band

**Model**: strong (one selection gesture model for the canvas and the band; Seq*'s parts). **Base**: `struct-viewer`
after TESTS-2's merge (`git log --oneline -1` shows the base the launch names, or later; stop otherwise). Branch
`struct/sequence-2`. PLAYBACK runs beside you (the camera, Snapshots, Story, Preset's preview, the console): stay out of
its files.

**Why**: slice-6's plan, stage 1; slice-5's `review.md` › The sequence band, The sequence band and the model (the
clicks only). The author, 2026-12-01: "it requires clicking selection on the sequence twice to toggle it. also, the
sequence selection should also be "additive by default" so it behaves the same way as on the strucutre"; Compact "should
be option of "text", not a separate category"; chain names "smaller and bold"; "unobserved residues show have gray
background maybe?"; "the contrast on the wells in the dark mode is really bad".

**Read first**: those entries and their screenshots under
`/Users/davinci001/projects/molstar/molstar-v6/.scaffolds/struct/execution/slice-5/shots/` (ignored by git, so not in
your worktree: `review-band-*`, `review-sequence-style-compact.png`); `packages/struct/viewer/_spec/README.md` › the
sequence band; `packages/seq/*/_spec` for the parts you use; the selection model's gesture (`plugin/src/selection/`) and
SELECTION's Shift gesture (slice-5); `.scaffolds/principles/ui/rules.md`, `testing/rules.md` (§tests-replace).

**Items**, a commit at each:

1. **One click model for the canvas and the band**: a click on a selected residue or range deselects it in one click;
   a click on an unselected one adds it (additive by default, as on the structure); Shift extends (as now). One model
   in the selection's gesture, read by both: never a second path in the band.
2. **Unobserved residues** drawn on a grey background, so the range reads as residues. No hover, label or selection
   for them (the sequence loci is a separate PR; the author: "this means no hover event for unobserved residues yet"):
   no stand-in.
3. **The chain names on the ruler** aligned with the residue numbers' line, smaller and bold, in both themes (the "A" in
   light mode was off).
4. **Compact as an option of Text**: Style has two choices, Tracks and Text; Compact (the row height) is shown under
   Text only.
5. **One panel background**: resized taller, the panel below the band shows the band's background, not another.
6. **The wells' contrast in dark mode** as light mode has it: a token in `@molstar/ui`'s surfaces, not a local value.

**How**: tests per §tests-replace (the click model in its contract test, with the canvas and the band as its two
consumers); **the look in the app** (1TQN for the unobserved loop ~261–268; 1JJ2 or 1RB8 for many chains): use every
control each item names in a fresh tab of the built app
(`http://localhost:1343/.claude/worktrees/sequence-2/apps/struct-viewer/build/index.html?pdb=1tqn`, the preview server
`struct-viewer-lane`; your own tab), light and dark, and say what each did.

**Where**: a worktree at `.claude/worktrees/sequence-2` (made by the orchestrator). Touches the struct viewer's sequence
band and its settings, the selection's gesture model, `@molstar/ui`'s surface tokens, Seq*'s parts only where the band
needs an option. Not: the camera, Snapshots, Story, the command menu, the console (PLAYBACK). Headers per `AGENTS.md`.
Hot files never staged: the lockfile, manifests, configs, `.v6/`, `.scaffolds/`, `packages/struct/TODO.md`. Never
`git stash`. Write only in your worktree and your own temporary space. Never touch the network except the app's own
loads in the look.

**Checks**: `node .scaffolds/struct/execution/merge-checks.mjs --base struct-viewer` (it prints the quick lane's time
against the budget); Seq*'s tests if you touch `packages/seq`. Every test run with `--exclude '**/*particle*/**'
--exclude '**/*particle*' --exclude 'packages/prism/**'`, each its own argument. `check:workspace` fails in a worktree
(build assets): the orchestrator runs it after the merge.

**Commit as you go** (`struct(sequence-2): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`).
**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report it; don't work around it).

**Report** (under 600 words): commits; each item with its proof (a test red on its parent, or the look: the controls
used and what each did); new public API; each check with its exit code and count, and the quick lane's time; the
changelog text (for `.v6/changelogs/struct-sequence-2.md`); what to look at.
