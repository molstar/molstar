# Lane CLIPPING-2: the handles end with the section, clipping redone from the core tasks

**Model**: strong. **Owner**: a fresh agent (CLIPPING's agent is cold; rebuild from the CLIPPING row in `findings.md`
and the code). **Base**: `struct-viewer`, in the worktree given at launch (already reset and installed). Branch
`struct/clipping-2`. Beside you: the lane named at launch.

**Why**: the author, 2026-11-27, with a screenshot (a cut's handles and its ghost ellipse over the canvas while the
Selection panel's other sections were open): "the clipping UI/UX is really bad. also the clipping gizmos remain
visible even after the clipping panel is closed etc ... like -- really?". `fixes.md` › Open, "Clipping's UX": redo the
section after a look at Prism's and v5's clipping with the core tasks, not a story. [loop.md](../loop.md) › v5's
fidelity, Layout is checked.

**Read first**:
- `features.md` › Clipping (F-CLIP-1 … F-CLIP-6); views.md › Selection › Clipping (Prism's, as agreed for CLIPPING);
  `edge-cases.md` › Measurements, superposition, clipping, move.
- The plugin's clipping feature (`clipping.*`, the gizmo, the cuts' model), the viewer's Clipping section and its
  entry points ("Clip…", "Clip this…").
- Prism's clipping (`packages/prism/viewer/src/`: its section and handles) and v5's (`packages/plugin/ui/src/`
  `viewport/simple-settings.tsx`'s clipping, the structure clipping params) for what worked.

**Items**, a commit at each, a test each that fails on the parent:

1. **The core tasks first** (in your report, a short table before any code): what a person clips for (see a ligand's
   pocket inside a protein; a slab through a large assembly; cut a volume to see inside; hide the front half of a
   surface for a figure) and the fewest steps each takes in v5, Prism and ours today. Draft the section's redesign
   from that in `.scaffolds/struct/execution/slice-2/drafts/clipping.md` (the work folder is hot: write it, never
   stage it; I take it to the author). Then build it; where the draft departs from F-CLIP-2's agreed shape, say so.
2. **The handles end with the section**: the 3D handles show only while the Clipping section is open with an active
   cut; closing the section, the panel, switching tab or opening another tool hides them; the cut itself stays
   applied. The ghost look follows the same rule. Proof: jsdom and plugin tests for each way out.
3. **The redesigned section**: the core tasks in the fewest steps (a cut placed from the selection, a slab by two
   planes or a box, flip, size by drag on the canvas or by number), the cut list kept, every v5 clipping option still
   reachable (behind a fold if need be). Proof: tests per task; a v5 table.
4. **Specs**: the viewer's `_spec` › Selection › Clipping, the plugin's › Clipping; views.md where it changed (after
   the author's word on the draft, the orchestrator applies it; you write the spec for what you built).

**How**:
- Headless first; commands for every action.
- The layout rules; `pnpm check:layout --filter struct-viewer-selection` (and clipping stories), never beside a test
  run.
- Nothing new in the plugin's minimal spec (+145.2 of +147 kB: measure) or the app's start budget (4,914,000, about
  4,893,000 now: measure).
- Code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/clipping-2`. Touches the plugin's clipping feature and gizmo, the viewer's Clipping
section and entry points, their tests, specs and stories. Not other sections' form controls (FORMS-2, beside you): if
the section needs a control rule, take FORMS-2's (ask me).

**Rules**:
- Headers: `@author David Sehnal <david.sehnal@gmail.com>`, year range to 2026.
- Hot files never staged: the lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`.
- Never `git stash`. No network. No browser pane. Leave nothing running; wait for any background work before ending
  your turn.

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks).

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system.

**Report** (under 350 words): commits; the core-task table; each item with its proof; the v5 table; where the build
departs from F-CLIP-2; checks; the changelog text; what to look at in the pane (1TQN in the app: clip to the heme's
pocket from a selection, close the section and see the handles go, a slab, flip, the cut list).
