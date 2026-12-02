# Lane SELECTION-ANY: a selection of any kind, consumers filtering, granularities per kind

**Model**: strong. **Owner**: a fresh agent (SELECT-3's agent is cold; rebuild from SELECTION, SELECTION-2 and
SELECT-3 in `findings.md` and the code). **Base**: `struct-viewer`, in the worktree given at launch (already reset and
installed). Branch `struct/selection-any`. Beside you: the lane named at launch.

**Why**: the author, 2026-11-27: "our 'selection manager/model' should be able to persist any kind of selection. and
the depeding on the UI that uses we filter that. And this shoudl lead to clipping volumes etc. and also this means
there is a gap in the 'granularities' .. e.g. to be able to select entire 'shape'". Agreed "As recommended" the same
day: `selection.md` › A selection of any kind (the design to build), from `drafts/selection-any.md`.
[loop.md](../loop.md) › v5's fidelity, Layout is checked.

**Read first**:
- `selection.md` › The live selection and A selection of any kind, in full; `interaction.md` (picking, granularity).
- The engine's `Loci` (`packages/model/src/model/loci.ts`: the union, `areEqual`, `isEmpty`, `remap`, bounding
  spheres, `Granularity`) and the volume, shape and particle loci modules.
- The plugin's selection model (`selection/model.ts`: `Parts` is structure-only), `features/selection/` (commands,
  bindings, the mark), and every consumer of `models.selection` (grep it).
- v5's `LociSelectManager` (`packages/plugin/core/src/state/manager/interactivity.ts`) for how it marked any kind.

**Items**, a commit at each, a test each that fails on the parent:

1. **The engine's granularities**: `Loci.Granularity` gains Volume (cell, segment, whole volume), Shape (group,
   instance, whole shape) and Particles (particle, whole list) levels, in `@molstar/model` with its tests; measured:
   nothing added on the hot path (say how you measured).
2. **The model**: parts of any kind by node, one kind per node; an adapter per kind (add, subtract, toggle, extend,
   is-empty, count and words, bounding sphere, remap on a rebuild), lazy past structures; the commands (`selection.set`,
   `.toggle`, `.extend`, `.clear`, `.restore`) take any kind; the history and Restore cover every kind; view state as
   today. Proof: plugin tests per kind (a volume's cells, a shape's groups and whole shape, particles), a rebuild's
   remap, the history.
3. **Picks and marks**: in Select mode a click on a volume, a shape or a particle selects at its kind's level; the
   mark (SELECT-3's color) draws on every kind; the level menu shows the levels of the kinds in the scene, one kept per
   kind (`selection.set-granularity { kind, level }`). Proof: tests of the bindings and the menu.
4. **Consumers filter**: per `selection.md`'s list: structure readers greyed with their reason when no structure part
   is selected, and saying what they use when the selection holds others; Clipping's Front away, Slab and Around it,
   Focus and the frame placed from any part; the summary chip by kind ("2 residues · 14 volume cells · 1 shape").
   Proof: jsdom tests per consumer; a test that a volume's selected cells get a cut (with CLIPPING-2 merged).
5. **Specs**: the plugin's › Selection, › Bindings; the viewer's › Selection, › Canvas toolbar; `@molstar/model`'s
   Loci notes; views.md where it changed.

**How**:
- Headless first; commands for every action.
- The layout rules; `pnpm check:layout --filter struct-viewer-selection` and the volume, particles stories, never
  beside a test run.
- Nothing new in the plugin's minimal spec (+145.2 of +147 kB: the adapters past structures lazy) or the app's start
  budget (4,914,000): measure, and trim before you add.
- Code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/selection-any`. Touches `@molstar/model`'s loci (granularity), the plugin's selection
model, features and bindings, the viewer's selection views, the level menu and consumers, their tests, specs and
stories. Not the sequence band's views (SEQ-BAND-2, beside you): if the band's selection needs a change, say so.

**Rules**:
- Headers: `@author David Sehnal <david.sehnal@gmail.com>`, year range to 2026.
- Hot files never staged: the lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`.
- Never `git stash`. No network. No browser pane. Leave nothing running; wait for any background work before ending
  your turn.

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks), with `apps/struct-viewer` and `packages/model` in the test
filter.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system.

**Report** (under 350 words): commits; each item with its proof; the engine change and its measurement; checks; the
changelog text; what to look at in the pane (EMD-1832 in the app: select cells on its isosurface, the chip by kind,
Clip… › Around it from them; a shape's whole shape at its level; 1TQN with a residue and a volume region selected,
Color greyed with its words).
