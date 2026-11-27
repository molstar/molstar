# Lane SEQ-BAND-2: Prism's band on the canvas's ink, in its own section

**Model**: strong. **Owner**: a fresh agent (SEQ-BAND's agent is cold; rebuild from the SEQ-BAND row in `findings.md`
and the code). **Base**: `struct-viewer`, in the worktree given at launch (already reset and installed). Branch
`struct/seq-band-2`. Beside you: the lane named at launch.

**Why**: the author, 2026-11-27, ours beside Prism's: "the seq view isn't how we agreed to do it either (on the same
'ink' as the canvas) and this was already implemented in prism (although i do want to keep a separate section now, not
the overlap we had there)". Ours: a framed card on its own background, the whole chain squeezed into one overview
strip, its track named "letters", no ruler, no secondary structure. Prism's: on the canvas's ink, a ruler with residue
numbers, residue boxes, the secondary-structure track, a range brush. views.md says "on the canvas's background".
[loop.md](../loop.md) › Layout is checked.

**Read first**:
- `fixes.md` › Open: "The sequence band isn't the agreed one", "The floating stage pane covers the sequence band".
- views.md › Sequence band; the viewer's `_spec` › Sequence.
- Prism's sequence band (`packages/prism/viewer/src/sequence/` and where Prism mounts it: its tracks, ruler, brush,
  ink, the legend card) to port, not re-invent; Seq*'s viewer and SeqViewSpec through their public exports
  (`packages/sequences/AGENTS.md`).
- Ours: the viewer's `views/sequence/`, the stage's split pane, `canvas-ink.ts`.

**Added (the author, 2026-11-27, with screenshots of ours and Prism's 1JJ2)**: "the ruler shoudl be on top. and
multiple chains should be visualized on a single track as a 'complex', not multiple lines ... that was the whole point
of building the seq* so we can do things like these (see prism with packages/sequences in use with this)": the ruler
above the tracks; every chain on one row, a block a chain named by its chain id on the ruler, through Seq*'s complex
layout as Prism uses it.

**Items**, a commit at each, a test each that fails on the parent:

1. **Prism's band ported**: its tracks (residue boxes, the secondary-structure track), the ruler with residue numbers,
   the range brush, the legend card, drawn on the canvas's ink (the canvas's background and its theme, no frame of its
   own), in our separate section above the canvas (the split pane kept, resizable, never over the structure). The
   tracks' names as Prism's; no "letters" label. Whatever Prism's band needs from Seq* comes through Seq*'s public
   exports; a gap there is reported, not patched by path. Proof: jsdom and Node tests of the layout and the ink.
2. **Behaviour kept**: hover, selection (SELECT-3's toggle and Shift range), focus, the Sequence node's inspector
   (tracks, chains, letters, follow, legend), trajectories and ensembles as SEQ-BAND built them. Proof: the existing
   tests green, new ones for the brush and the ruler.
3. **The floating stage pane below the band**: a floating pane opens inside the canvas, below the band, and draws
   above every stage chrome (the band's divider never over it). Proof: a test of the default box and of the stacking.
4. **Specs**: the viewer's `_spec` › Sequence and Stage; views.md where it changed.

**How**:
- Headless first.
- The layout rules; `pnpm check:layout --filter struct-viewer-sequence` and the places stories, never beside a test
  run.
- Checked in the app, not only a story: say what you ran headless (a jsdom mount of the app's composition).
- Lazy: the band's code stays in its chunk. Nothing new in the plugin's minimal spec (+145.2 of +147 kB) or the app's
  start budget (4,914,000, about 4,895,000 now): measure.
- Code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/seq-band-2`. Touches the viewer's `views/sequence/`, the stage's split pane and the
places' floating pane, the canvas ink, their tests, specs and `Viewer/Sequence` stories. Not Prism's package (read
only) and not the Clipping section (CLIPPING-2, beside you).

**Rules**:
- Headers: `@author David Sehnal <david.sehnal@gmail.com>`, year range to 2026.
- Hot files never staged: the lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`.
- Never `git stash`. No network. No browser pane. Leave nothing running; wait for any background work before ending
  your turn.

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks), with `apps/struct-viewer` and `packages/sequences` in the
test filter.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system.

**Report** (under 300 words): commits; what was ported from Prism and what was not (and why); each item with its
proof; checks; the changelog text; what to look at in the pane (1TQN in the app: the band's ink, ruler, secondary
structure, brush a range, hover; a floating pane below the band).
