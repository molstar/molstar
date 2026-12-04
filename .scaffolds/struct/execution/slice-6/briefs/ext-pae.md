# Lane EXT-PAE: the PAE's carried items and debug helpers

**Model**: Sonnet (scoped: Model Archive's PAE, carried since slice-3; one small extension). **Base**: `struct-viewer`
after FIX-1's and EXT-DATA's merges, at the launch's commit (`git log --oneline -1` shows it, or later; stop otherwise).
Branch `struct/ext-pae`. EXT-ANALYSIS runs beside you (DNATCO, SB-NCBR, ANVIL, model export, kinemage): stay out of its
files.

**Why**: slice-6's plan, stage 2 (`plan.md` › Stage 2). The PAE items were carried since slice-3's record
(`.scaffolds/struct/records/slice-3/2026-11-29-slice-3.md`, "For slice-5's walk"): "the secondary tone reading olive
near the select green in 3D; the scored diagonal segment faint on light cells; Settings closing the PAE pane and its
box; the legend's rows by the owner's range names ("Aligned range") would need a name on `highlight.mark`; the PAE glyph
kept". Debug helpers is the twelfth extension.

**Read first**: `packages/extensions/model-archive/_spec/README.md` (› The plot, the box, the marks' tones) and its
TODO; `packages/extensions/model-archive/src/pae/` and `struct-viewer.tsx`; the record above and slice-3's
`findings.md` rows MODEL-ARCHIVE, PAE-BOX, PAE-BOX-2, EXT-ICONS; `.scaffolds/struct/design/extensions.md`; the debug
helpers' v5 behaviour (`packages/extensions/debug-helpers/src/`, `apps/viewer/src/extensions.ts`);
`.scaffolds/principles/ui/rules.md`, `testing/rules.md` (§tests-replace).

**Items**, a commit at each:

1. **The secondary tone**: in 3D on AF-Q8W3K0 it reads olive near the select green; pick a default secondary tone
   distinct from the hover and select colours in both themes (the tones are look params already: change the default,
   not the mechanism), checked against the theme's select and highlight colours.
2. **The scored diagonal segment**: faint on light cells; draw it with a contrast that reads on any cell (an outline or
   the theme's ink by the cell's luminance), in both themes.
3. **Settings closing the PAE pane and its box**: opening Settings must not close the PAE pane or clear its box; find
   why (a pane layout rule, a focus or a view swap) and fix it through the pane's rule, not a PAE special case.
4. **The legend's rows by range names**: the legend names the box's ranges by their owner's names ("Aligned range")
   where it now shows a generic label; if that needs a name on `highlight.mark`, add it as an optional field (a
   plugin API addition: say so in the report).
5. **The PAE glyph**: kept as is (the author, slice-3) unless it no longer renders at the toolbar's one icon size
   (PATTERNS-2): check, and fix the size only.
6. **Debug helpers**: v5's debug helpers (bounding spheres, clip objects, image and mesh helpers) as a lazy extension
   through the host: their toggles where v5 has them (the canvas's debug options in Settings, or the place
   `extensions.md` names), off by default.

**How**: tests per §tests-replace (a test of each behaviour, red on its parent where it is a fix); **the look in the
app**: AF-Q8W3K0 (`http://localhost:1343/.claude/worktrees/ext-pae/apps/struct-viewer/build/index.html?afdb=Q8W3K0` or
the load the Model Archive spec names; the preview server `struct-viewer-lane`; your own tab), light and dark: the
pane, a box, the tones in 3D, Settings opened and closed, the legend; a debug helper toggled on 1TQN. Say what each did.

**Where**: a worktree at `.claude/worktrees/ext-pae` (made by the orchestrator). Touches `packages/extensions/
model-archive`, `packages/extensions/debug-helpers` (its struct parts), the struct viewer's composition, the pane's
layout rule if item 3 needs it. Not: the five extensions of EXT-ANALYSIS. Engine files (`packages/graphics`, `model`,
`core`) only with the author's word: stop and report. Manifests, tsconfigs, the lockfile and `biome.json` (a
`noRestrictedImports` block for debug helpers' struct part) are hot files: change them, don't stage them; list them in
the report. Headers per `AGENTS.md`. Never `git stash`. Write only in your worktree and your own temporary space. Never
touch the network except the app's own loads in the look.

**Checks**: `node .scaffolds/struct/execution/merge-checks.mjs --base struct-viewer` (the quick lane against the 40 s
budget). Every test run with `--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`,
each its own argument. `check:workspace` fails in a worktree: the orchestrator runs it after the merge.

**Commit as you go** (`struct(ext-pae): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`). **Stop
when** the checks are green, or the same check failed twice after a fix, or a step needs an engine change (report it),
or a step is refused by the permission system (report it; don't work around it).

**Report** (under 500 words): commits; each item with its proof (a test, and the look: the controls used and what each
did); the hot files changed; new public API; each check with its exit code and count, and the quick lane's time; the
changelog text (for `.v6/changelogs/struct-ext-pae.md`); what to look at.
