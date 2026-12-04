# Lane FIX-1: Gate 1's review

**Model**: strong (Scene's inspector layout, the band's copies through the link, Export's crop model). **Base**:
`struct-viewer` at the launch's commit (`git log --oneline -1` shows it, or later; stop otherwise). Branch
`struct/fix-1`. EXT-DATA runs beside you (Home's sources, formats, the canvas background): stay out of its files.

**Why**: the author's Gate 1 look at stage 1 merged, collected in `slice-6/review.md` (the author, 2026-12-01: "collect
it, there will be more"; then "i suggest we do a fix lane for these"). Every entry there is decided **here (FIX-1)**.
Three are repeats of things the author asked for before ("the scene panel still has broken layout :///", "why is the A
so close to the edge still"): fold-back B3 is why. Use the controls.

**Read first**: `slice-6/review.md` (every entry: what was seen, what is expected); `.scaffolds/principles/ui/rules.md`;
`testing/rules.md` §tests-replace; `packages/struct/viewer/_spec/README.md` › Scene, the sequence band, Export;
`packages/seq/*/_spec` for the band's parts; v5's `packages/plugin/ui/src/viewport/screenshot.tsx` (`CropControls`) and
the screenshot helper it drives. Two rules from the author: a look bug becomes one shared `@molstar/ui` pattern used by
every view, not a local patch; a fix goes through the architecture (features, behaviours, ports, registries).

**Items**, a commit at each:

1. **Scene › other rows' inspector**: no second fold titled with the row's label (`OtherInspector`,
   `views/scene/scene-other-rows.tsx` ~495); the body right under the pinned header; the fold kept on the tree row's
   inline body only. Every extension row, not only Unit cell.
2. **Scene › the inspector's layout**: on 1RB8 with Sequence picked, the inspector fills the pane below the tree to its
   bottom, one scroll for its body (no blank band under a cut-off last row, no inner scroll for the chains' list unless
   a shared rule caps it), its first row (Style) in view when picked. Find why the body stops short (a fixed or stale
   height, a flex child without `min-height: 0`, the pinned header's measure) and fix it as the shared pattern every
   view's inspector uses. Check it on every Scene row kind and on the State tree's inspector.
3. **The band › the ruler's chain name**: an inset from the band's left edge like the numbers' and the letters' (the
   band's padding, one token).
4. **The band › copies collapsed into one row** ("A ×60 · copy 1"): its hover **and** its selection mark every copy the
   row stands for (decided, the author: "selection too, mark all copies"), through the link's loci and the one click
   model SEQUENCE-2 built (canvas and band one gesture). "Every chain apart" keeps one copy a row and marks that copy.
   A test with a multi-copy assembly (a small fixture, not 1RB8's 300 chains): hover and a click on the collapsed row
   reach every copy; apart, one.
5. **The band › the feature tracks' vertical inset**: secondary structure and every feature track keep a block inside
   its track (one value shared by the tracks, Seq*'s track layout or a token), in Tracks and zoomed in.
6. **The band › the ruler's hover mark** (the blue tick): follows the hovered position at every pointer move and goes
   when the pointer leaves (today it stays where the pointer entered until a leave and a re-enter). A failing test
   first.
7. **Export › the crop controls' place**: Auto-crop, Crop, Reset crop in a row outside the preview (below it, as v5),
   never over the picture or the box's handles; the preview centred in its well.
8. **Export › the crop's logic**, v5's model: **Auto-crop** a switch ("Auto-crop On/Off"; on: every render crops to the
   content, the box follows); off, **Crop** crops once to the content now, **Reset crop** (only when the box isn't the
   full frame) restores the full frame; dragging the handles sets a manual crop; each change one step; the switch, the
   buttons and the box always agree; the exported image is the box shown. Tests for every transition (on → off, Crop,
   a drag, Reset, back on), then the look.

**How**: tests per §tests-replace (each behaviour in its contract test; a fix's test red on its parent); **the look in
the app**: use every control each item names in a fresh tab of the built app
(`http://localhost:1343/.claude/worktrees/fix-1/apps/struct-viewer/build/index.html?pdb=1rb8` for items 2–6, `?pdb=1tqn`
for 1, 7, 8; the preview server `struct-viewer-lane`; your own tab), light and dark, and say what each did. For item 6
sample the mark's position across several moves, not one. The pane is often hidden: read by text and measure by script
where a screenshot can't be taken; say which.

**Where**: a worktree at `.claude/worktrees/fix-1` (made by the orchestrator). Touches Scene's other rows and the
inspector's frame, `@molstar/ui`'s shared layout where item 2 needs it, the band and Seq*'s parts it needs (the ruler,
the tracks, the link), the plugin's sequence feature (item 4), Export's image card and its model. Not: Home's sources,
formats, the canvas background (EXT-DATA). Engine files (`packages/graphics`, `model`, `core`) only with the author's
word: stop and report. Headers per `AGENTS.md`. Hot files never staged: the lockfile, manifests, configs, `.v6/`,
`.scaffolds/`, `packages/struct/TODO.md`. Never `git stash`. Write only in your worktree and your own temporary space.
Never touch the network except the app's own loads in the look.

**Checks**: `node .scaffolds/struct/execution/merge-checks.mjs --base struct-viewer` (it prints the quick lane's time
against the 40 s budget); Seq*'s tests if you touch `packages/seq`. Every test run with `--exclude '**/*particle*/**'
--exclude '**/*particle*' --exclude 'packages/prism/**'`, each its own argument. `check:workspace` fails in a worktree
(build assets): the orchestrator runs it after the merge.

**Commit as you go** (`struct(fix-1): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`); a spec's
update in its fix's commit. **Stop when** the checks are green, or the same check failed twice after a fix, or a step
needs an engine change (report it), or a step is refused by the permission system (report it; don't work around it).

**Report** (under 700 words): commits; each item with its proof (a test red on its parent, and the look: the controls
used and what each did); item 2's cause; new public API; each check with its exit code and count, and the quick lane's
time; the changelog text (for `.v6/changelogs/struct-fix-1.md`); what to look at.
