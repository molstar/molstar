# Lane SEQ-BAND: the sequence band, the Sequence node and its inspector, the trajectory row

**Model**: strong. **Owner**: a fresh agent. The plugin's sequence feature and Scene's Sequence group exist from
slice-1 (`features/sequence/`, `scene-tree.ts`'s `sequence` group); the band and its inspector are to finish.
**Base**: `struct-viewer`, in the worktree given at launch (already reset and installed). Branch `struct/seq-band`.
Beside you: the lane named at launch.

**Why**: the slicing plan's SEQ-BAND row (B, 5) asks for:
- the sequence band, the Sequence node and its inspector, tracks and colors;
- the trajectory row and canvas bar;
- the ui gap: `TimelineRow`'s actions slot.

`Mocks/Sequence` shows the design. [loop.md](../loop.md) › v5's fidelity, Layout is checked.

**Read first**:
- `.scaffolds/struct/design/views.md` › Sequence band (in full: the band only the sequences, no head and no controls of
  its own; the Sequence node's row and eye; its inspector's order; `sequence.set-chains` with a searchable chain
  checklist for 1,000 chains; the tracks in the composition's order; an ensemble's one node; EC-44, EC-124, EC-125).
- The trajectory row and canvas bar lines in views.md.
- Seq*'s `packages/sequences/AGENTS.md` and its viewer's public API (SeqViewSpec, how a host embeds it).
- The plugin's `features/sequence/` (its adapter, `sequence.*` commands, `models.sequence`) and `features/trajectory/`.
- The viewer's Scene (the Sequence group, the inspector), the stage's split pane (StagePane) and `playback.tsx`.
- ui's `TimelineRow`.
- `Mocks/Sequence` (to retire).
- v5's sequence panel (`packages/plugin/ui/src/sequence.tsx`: its modes and chain picks) for fidelity.

**Items**, a commit at each, a test each that fails on the parent:

1. **Audit first**: list what slice-1 left against views.md's Sequence band lines (a short table in your report),
   then build the gaps.
2. **The band**: the Seq* viewer as a pane of the split stage above the canvas, resizable by its edge, never over the
   structure. It shows the followed structure's sequence in Tracks or Text, linked to hover, selection and focus, laid
   out as SeqViewSpec lays out the complex (a block a chain, named by its chain id), with no head or controls of its
   own. The defaults are EC-44, EC-124 and EC-125. Proof: jsdom and Node tests.
3. **The Sequence node and its inspector**: its facts on its row ("3 tracks · auto") and its eye showing the band.
   The inspector holds style, letters and chains, then follow and the legend, then the tracks ("2 hidden"). Chains go
   through `sequence.set-chains { structure, chains, apart }` behind a checklist with a search by chain id. An
   ensemble has one node for the group. Edits go on the one undo stack. Proof: tests, including 1,000 chains through
   the search with the checklist virtual.
4. **The trajectory row and canvas bar**: as views.md has them, with `TimelineRow`'s actions slot filled in ui. Proof:
   tests.
5. **Mock retired**: `Mocks/Sequence` deleted; `Viewer/Sequence` stories (the band, tracks, a big structure, a
   trajectory, NMR models). **Specs**: the viewer's `_spec` › Sequence; ui's timeline spec; views.md where it changed.
   Proof: the Storybook's type check; the sections.

**How**:
- Headless first; commands for every action.
- Seq*'s viewer through its public exports only (packages own their dependencies; never `src` by path).
- The layout rules (`pnpm check:layout`; no wrapped strips; every field labelled).
- Lazy: the band and the inspector's code in chunks loaded on first show. Nothing new in the plugin's minimal spec
  (+144.4 of +145 kB: measure) or the app's start budget (4,880,000).
- Code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/seq-band`. Touches:
- the viewer's sequence band and the Sequence inspector (a new `views/sequence/`, Scene's Sequence group rows);
- the stage pane;
- ui's `TimelineRow`;
- the plugin's sequence and trajectory features, for a missing argument;
- their tests and specs;
- `Mocks/Sequence` and stories.

**Rules**:
- Headers: `@author David Sehnal <david.sehnal@gmail.com>`, year range to 2026.
- Hot files never staged: the lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`.
- Never `git stash`. No network. No browser pane. Leave nothing running.

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks), plus `packages/sequences` in the test filter. Run
`pnpm check:layout` alone at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system.

**Report** (under 400 words): commits; the audit table; each item with its proof; a v5 table; checks; the changelog
text; what to look at in the pane (1TQN: the band, hover a residue in it, select a chain range, hide two tracks, a
structure of many chains with the search, a trajectory's row).
