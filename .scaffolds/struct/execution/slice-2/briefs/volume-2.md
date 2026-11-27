# Lane VOLUME-2: the level controls show their value, streamed density's histogram, scrubbing

**Model**: strong. **Owner**: a fresh agent (VOLUME's agent is cold; rebuild from the VOLUME row in `findings.md` and
the code). **Base**: `struct-viewer`, in the worktree given at launch (already reset and installed). Branch
`struct/volume-2`. Beside you: the lane named at launch.

**Why**: the author, 2026-11-27, with screenshots of Density streaming's inspector (2Fo-Fc, Fo-Fc) and a downloaded
map's (PDBe X-ray map of 1TQN): "the volume control doesn't show what's the current iso value! also the histogram is
missing (but shows for normal volumes) however, 'scrubbing' is broken for the normal density on the control".
[loop.md](../loop.md) › Layout is checked.

**Read first**: views.md › Volume controls (the level rows, the histogram, σ | abs); the viewer's `_spec` › Volume;
the viewer's `views/volume/` and Scene's density rows; ui's histogram; the plugin's volume feature and its streaming
(how a streamed channel's data and statistics arrive).

**Items**, a commit at each, a test each that fails on the parent:

1. **Each level shows and takes its value**: every level row (a map's, each streamed channel's, a negative level's)
   shows its value in the unit chosen (σ or abs) beside the histogram, as a number field you can type into; the
   marker and the field move together; one edit one undo step. Proof: jsdom tests per row kind.
2. **Streamed density's histogram**: a streamed channel's histogram drawn as a map's is (find why the well is empty:
   the stream's volume carries no histogram, or the row never reads it; fix it at that cause; a histogram per read
   region, kept as the region changes). Proof: a test with a recorded stream (no network).
3. **Scrubbing a map's level**: dragging the marker on the histogram moves the level live and commits one step on
   release (find why it doesn't: reproduce in jsdom with pointer events first). Proof: a drag test that fails on the
   parent, for a map and for a streamed channel.
4. **Specs**: the viewer's `_spec` › Volume; ui's histogram spec where it changed.

**How**: headless first; the layout rules (`pnpm check:layout --filter struct-viewer-volume`, never beside a test run);
nothing new in the plugin's minimal spec (+145.3 of +147 kB) or the app's start (4,914,000): measure. Code and specs
cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/volume-2`. Touches the viewer's volume views and density rows, ui's histogram, the
plugin's volume and streaming for a missing statistic, their tests, specs and `Viewer/Volume` stories.

**Rules**: headers (`@author David Sehnal <david.sehnal@gmail.com>`, 2026); hot files never staged; never
`git stash`; no network; no browser pane; leave nothing running, and wait for background work before ending your turn.

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks), with `apps/struct-viewer` in the test filter and
`codes.test.ts` run.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 250 words): commits; each item with its proof and its cause; checks; the changelog text; what to look
at in the pane (1TQN's density streaming: both channels' values and histograms, type a value; EMD-1832 or 1TQN's map:
drag the level).
