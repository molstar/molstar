# Lane EXPORT-2: the image's crop, a quiet preview, the busy overlay's threshold

**Model**: strong. **Owner**: a fresh agent. EXPORT was built by LOOKS' agent, which is now cold; rebuild the context
from the EXPORT row in `findings.md` and the code. **Base**: `struct-viewer`, in the worktree given at launch
(already reset and installed). Branch `struct/export-2`. Beside you: the lane named at launch.

**Why**: the author's look at Export › Image, 2026-11-27, with screenshots:
- "the image export crop should be resizable"
- "the auto-crop should be the default"
- "it could end up in weird 'selected' state" (the whole preview tinted blue, the crop's dashed box over it, as if
  the frame were selected)
- "later depending on if animation export is loaded, it should be part of the same panel" (Prism's "Image &
  animation" section with an Image | Animation switch)
- "when switching transparent on and off (and the other props too), the task panel shows up. and then the small
  resolution pops in the bottom left. that's very bad UX!" (a status message "✓ 320 × 308" after each preview render)
- "it seems to be triggering the 'big overlay' almost immediately in general."

See [loop.md](../loop.md) › Layout is checked.

**Read first**:
- The viewer's `views/export/` (`export-model.ts`, the preview, the crop: `setCrop`, `resizeCrop`, `nudge`, Auto-crop)
  and the plugin's `features/export/` (`export.image`, its dry run, the preview path).
- The status bridge (`viewer/src/status.ts`: the busy overlay, F-SHELL-12) and ui's `status/`. HIST-LOG added tasks
  with parts there.
- `config.reporting.tasks.showAfterMs` and the reporting design (`.scaffolds/struct/design/reporting.md` › Tasks,
  progress and cancellation; Language).
- views.md › Export, and Prism's Export section (`packages/prism/viewer/src/` its image and animation section) for
  the switch.

**Items**, a commit at each, a test each that fails on the parent:

1. **A resizable crop.** The crop box takes handles on its edges and corners, and a drag inside it moves it. It is
   kept inside the frame and at least `config.export.crop.minPx` (`clampCrop`, `resizeCrop`). The keys already
   designed still work. One state for the crop: no "selected" tint over the preview. Find what draws the tint (the
   pointer's selection, a focus ring, a pressed state left on) and remove it at its cause.
   Proof: jsdom drag tests, and a test that the tint never shows.
2. **Auto-crop by default.** A new export starts auto-cropped. Crop gives a box to edit. Reset crop returns to Auto
   (or to the whole frame: decide, and say why in the spec).
   Proof: tests.
3. **A quiet preview.** Rendering the preview after an option changes (Transparent, Axes, a resolution) is not a
   person's task:
   - nothing goes to the status line (no "✓ 320 × 308" message);
   - no task pill;
   - no busy overlay.

   Only Copy, Download and a long tiled export are tasks that report. Make the preview's runs silent at the source:
   a run option or origin the status bridge ignores, not a filter on the message text.
   Proof: tests that toggling Transparent posts nothing and shows no task.
4. **The busy overlay's threshold.** The big overlay appears almost at once for any task. It should show only for a
   person's blocking task that runs past a delay (a config item: start from reporting.md's numbers, or about 1 s if
   it has none). A short task never flashes it. The status line's task pill keeps its own `showAfterMs`.
   Proof: tests with fake timers (a 200 ms task shows nothing; a 3 s export shows the overlay after the delay, with
   Cancel).
5. **The section ready for Animation.** Image stays the section's content. When an animation export is composed (an
   extension's `export-output` part, slice-3), the section becomes "Image & animation" with an Image | Animation
   switch, as Prism's. Build the slot and the switch, shown only when a second output is registered, and test it with
   a stub output. Nothing about animation itself.
   Proof: tests; the spec.
6. **Specs**: the viewer's `_spec` › Export and Stage › Busy; views.md where it changed.

**How**:
- Headless first, with commands for every action.
- Follow the layout rules (`pnpm check:layout`).
- Nothing new in the plugin's minimal spec (+144.4 of +145 kB). The app's start budget is 4,910,000: measure it, and
  say what you added.
- Code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/export-2`. Touches the viewer's `views/export/`, `status.ts` and the stage's busy
overlay; ui's `status/` for a missing option; the plugin's export and reporting for a run option; their tests, specs
and the `Viewer/Export` stories.

**Rules**:
- Headers: `@author David Sehnal <david.sehnal@gmail.com>`, year range to 2026.
- Hot files are never staged: the lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`.
- Never `git stash`. No network. No browser pane. Leave nothing running.

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks), with `pnpm check:layout` alone at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system.

**Report** (under 350 words):
- commits;
- each item with its proof;
- what drew the "selected" tint;
- the overlay's delay and where it is configured;
- checks;
- the changelog text;
- what to look at in the pane (`Viewer/Export/Image`: resize the crop by a corner, toggle Transparent three times:
  nothing pops; a large print-size Download shows the overlay after the delay).
