# Fixes: slice-2's small findings

Slice-1's three carried items (`../slice-1/fixes.md`, Open) fixed here, below.

## Open

(none)

## Fixed

FIDELITY (`1c417d861`):

- **A panel's header is not centred on the rail's row** (the author, 2026-11-26, screenshots of Scene's header: the
  title and ✕ sit above the rail icon's centre line). Kind: look. Owner: FIDELITY. Done when: the shell's panel header
  is one `@molstar/ui` pattern whose row height and centre match the rail's, used by every view, with a test of the
  shared tokens; looked at in the pane.
- **Home's Download structure lost v5's details** (the author, 2026-11-26, against v5's "PDB Id(s) 1tqn, Server PDBe,
  Variant Updated (bcif)"). v5's `DownloadStructure` (`packages/plugin/core/src/state/actions/structure.ts`): per source
  an example id, a labelled id field with its description, the server with its variant, encodings (PDB-IHM, AlphaFold
  DB), SWISS-MODEL, PubChem, URL with format, the options (as trajectory, …). Built: a Server select only, an empty id;
  `data.load-entry` has no variant or encoding. Kind: missing design (fidelity). Owner: FIDELITY. Done when: every v5
  load action's params reachable from Home and the plugin's commands, field by field, with tests.

- **The inspector's header scrolls away with its body** (the author, 2026-11-26, screenshots of Scene's inspector:
  "the header should stay in place. again a 'common' rule"). Kind: look. Owner: FIDELITY. Done when: `@molstar/ui`
  gives a header-and-scrolling-body pattern (the header pinned, the body scrolling under it) used by panels, sections
  and the inspector; a test of its structure; looked at in the pane.
- **A Uniform color's swatch draws empty** (the orchestrator, from the author's same screenshot: Color "Uniform",
  value 204, 204, 204, the picked swatch dark and empty). Kind: bug. Owner: FIDELITY. Done when: the quick section's
  swatch for a uniform theme shows its value, with a test.
- **The Uniform swatch's second press opens no picker** (the author, 2026-11-26: "clicking the uniform color swatch 2nd
  time should bring up the color selection palette"). Kind: missing feature (ui's `ColorTile` has it; not wired).
  Owner: FIDELITY. Done when: the second press on a picked Uniform swatch opens the picker, a pick is one undo step,
  as the swatches' common behaviour; tests.


FIX stage A (`28f25d29f`):

- **1CBS draws as sticks, not the default look** (the orchestrator's look at SHELL's merge, 2026-11-26,
  `Struct*/Viewer/Viewer/Default`; reproduced in the pane; cause found by SHELL). The plugin's `auto` preset
  (`packages/struct/plugin/src/features/look/presets.ts` ~249) inverts the engine's medium-size branch: the engine
  picks polymer-and-ligand when residues ÷ gaps > 3 (infinite with no gaps); the port only when
  `polymerGaps > 0 && residues/gaps < gapRatio`, so 1CBS (137 residues, no gaps) falls to atomic detail. Kind: bug
  (blocks Gate 3's core tasks). Done when: a test that 1CBS's auto preset is polymer-and-ligand, and the gap rule
  matches the engine's on both sides of the ratio.
- **Settle in a page that draws no frames** (slice-1's carried): a paused clock settles without a frame,
  `struct.plugin.clock-paused` once until a settle sees the clock running.
- **MolViewSpec stories at phone width** (slice-1's carried): the panel stacks under the canvas below 600 px.
- **`check:workspace`'s export check in a fresh worktree** (slice-1's carried): reads sources where `lib/` is unbuilt;
  `registry-compare` and `composition-check` still read built `lib/` (the TODO).
