# Lane PROGRESS: a download's pill shows its progress; legends off by default; no blink on a resize

**Model**: fast. **Owner**: a fresh agent (rebuild from TOOLBAR's and HIST-LOG's rows in `findings.md`). **Base**:
`struct-viewer`, in the worktree given at launch. Branch `struct/progress`. Beside you: the lane named at launch.

**Why**: the author, 2026-11-27, with a screenshot of the status line's pill ("◌ Download structure ✕", no bar):
"structure download doesn't show progress now". `fixes.md` › Open, "A download's pill shows no progress".

**Read first**: the plugin's reporting spec (Tasks: parts, progress); the viewer's `_spec` › Status and Stage › Busy;
`viewer/src/status.ts` (the bridge: tasks, parts, `holds`); ui's `status/status-line.tsx` and `task-list.tsx`;
the engine's download progress (the data read's runtime progress, bytes).

**Items**, a commit at each, a test each that fails on the parent:

1. **Reproduce and find the cause**: a headless test that runs a download through a recorded read (no network) that
   reports bytes, and asserts what the pill shows. Say whether the bytes reach the task list at all, as the root's or
   a part's, and whether TOOLBAR's bridge change (`79bae2bf4`: holding tasks, the pill until the overlay) dropped what
   was shown before.
2. **The pill shows progress**: a determinate part's progress (bytes, the largest or the current part) shows on its
   root's pill as a bar and words ("1.2 of 3.4 MB" where bytes are known, else "42 %"); indeterminate stays a spinner.
   The same for the overlay when a holding task runs. Proof: the test above, green; one for an indeterminate task.
3. **Legends off by default** (the author, 2026-11-27: "also legends should be off by default"): `viewerSpec.legends.show`
   false (`viewer/src/spec.ts` ~348); Show legend in Scene's "…" (LEGENDS) still turns one on with the corner. Proof:
   a test that a fresh viewer draws no legend and one Show legend draws its legend. The design's default is the
   orchestrator's to change (views.md); say where the viewer's spec states it.
4. **No blink on a resize** (the author, 2026-11-27: "when resizing panels: prism was a smooth resize, here it 'blinks'. aren't we
   remounting UI?"; measured: no remount, 0 nodes added or removed during a drag): `viewer/src/dom-canvas-host.ts`
   ~29 sizes the canvas (which clears it) and only `requestResize()`s, drawing a frame later; size and draw in the same
   `ResizeObserver` callback and never set a size the canvas has (Prism's `sources/canvas-host.ts`, its comment at ~14).
   Check the band's canvas the same way. Proof: a test that a resize draws in its callback; one that an unchanged size
   sets nothing.
5. **Specs**: the viewer's › Status, › Looks › Legends; ui's status spec where it changed.

**How**: headless; the layout rules (`pnpm check:layout --filter struct-viewer-viewer`, never beside a test run);
nothing new in the plugin's minimal spec (+145.3 of +147 kB) or the app's start: measure.

**Rules**: headers (`@author David Sehnal <david.sehnal@gmail.com>`, 2026); hot files never staged; never
`git stash`; no network; no browser pane; leave nothing running, and wait for background work before ending your turn.

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks), with `apps/struct-viewer` in the test filter and
`codes.test.ts` run.

**Report** (under 150 words): the cause; commits; the proofs; checks; what to look at in the pane (load 4V6X: the pill's
bar and bytes).
