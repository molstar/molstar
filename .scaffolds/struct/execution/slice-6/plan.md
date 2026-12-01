# Plan: slice-6

Work id `slice-6`. Written at slice-5's close. The author, 2026-12-01: "i am thinking we close slice 5 and then write
slice 6 plan which will fix things, add the missing extensions, and the other things we had planned for that slice. and
then slice 7 will be removing packages/{ai, sequences, prism} (plus the prism-related extensions)".

The input: slice-5's [review.md](../slice-5/review.md) (the author's second review, carried whole), slice-5's
`feedback.md` › Later, `packages/struct/TODO.md`, and slice-5's plan's row for slice-6. The loop is slice-5's with its
fold-back merged into the method and the principles (2026-12-01).

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| slice-1 … slice-5 | the plugin, the views, the first extensions, two fix rounds | built |
| **slice-6** (this) | the review fixed, the extensions complete | the review's entries in bundled lanes; v5's remaining extensions on Struct*; hosts; `models.session.summary`; the TODOs' v5 gaps |
| slice-7 | Prism and its packages removed | `packages/ai`, `packages/sequences`, `packages/prism/*`, `apps/prism-viewer`, `examples/minimal-prism-viewer`, and the Prism parts of the extensions (`prism-panel`, `prism-viewer-ui`, their `@molstar/prism-*` dependencies); the inventory, the docs, Storybook's registrations; Prism out of the deploy (`scripts/deploy.js`'s `prism/`); then Seq* next renamed: `@molstar/seqx-*` → `@molstar/seq-*` (core, viewer, ext-rondo, examples, storybook) and Storybook's `Seq* (next)` group → `Seq*` (the author, 2026-12-01: "after removal of packages/sequences ... seq's seqx gets renamed to jsut @molstar/seq and the header in stroybook drops the (next) for seq*"; each package keeps its own, the x dropped: "yes, drop the x from each package") |

`packages/ai` and the old Seq* (`packages/sequences`) are used only by Prism (checked 2026-12-01), so slice-7 removes
them with it. Slice-6 ports every extension that has a Prism part to Struct* first, so slice-7 only deletes.

## Stage 1: the tests, then the review's fixes

First, alone, so every later lane runs fast:

| Lane | Model | What |
|---|---|---|
| **TESTS** | strong | `review.md` › The test suites: every Struct* and Seq* (next) test file classified (contract, folded regression, scaffold, slow by waste, slow by nature) and acted on; the quick lane's budget (under 30 s together, a package under 10 s) measured and recorded; the layout check removed (the author, 2026-12-01: "an overreaction … should have just been an one-off run"); `merge-checks.mjs` recording the quick lane's time. No behaviour changes. |

Then four lanes, two at a time (PATTERNS-2 with SCENE-FORMS; SEQUENCE-2 with PLAYBACK), each owning its entries whole.
Between the two pairs, **TESTS-2** alone (strong; `briefs/tests-2.md`; the author, 2026-12-01: "Yes, plan it"): the
quick lane's 28 s floor by configuration (a shared jsdom under `isolate: false`, imports cut) and the viewer's tests read
and consolidated, no medium moves; the budget on a quiet machine.

| Lane | Model | The review's entries |
|---|---|---|
| **PATTERNS-2** (ui's shared patterns) | strong | the grouped select menu; submenu aim; the four interaction picks (menus on press, instant tooltips after the first, arrow keys in lists, right-click = ⋯); the toast's countdown as a border on Undo and its duration; sticky search in panels; double-click to auto-size a resize bar; one icon-strip size (Measure as Clipping's Cut); the eye's column without ⋯; a tree's minimum height and bottom padding; Preset's standard icons |
| **SCENE-FORMS** (late loaders, B5) | strong | the form's Type and Color theme from the catalog (every type and theme, loaded on pick); the inspector's form rebuilt on a new definition; v5's missing representation types on demand; the State tree's first open (reproduced first); the State tree inspector's gap; Unit cell's v5 properties; Assembly symmetry as one action; the adaptive mark as an option, off by default |
| **SEQUENCE-2** (the band) | strong | the click toggle and additive selection (one gesture model with the canvas); unobserved residues' grey; the chain names (aligned, smaller, bold); Compact as Text's option; one panel background; the dark wells' contrast |
| **PLAYBACK** (the camera and Snapshots) | strong | the camera's snapping transitions (a failing test first: Reset then Orient on a fresh load); Snapshots' row selection and ⋯ (a failed fix: the look clicks real rows); Play's transitions (a failed fix); Story's counter popover; the thumbnail placeholder; the state server out of the viewer; Preset's preview off; the console's `transparency, 1` |

Gate 1: the author looks at the fixed entries in the app (the look clicks every control an entry names, B3).

## Stage 2: the extensions

v5's viewer depends on 17 extension packages; Struct* has 4 of them (Assembly symmetry, geo export, Model Archive, video
export), plus the command language. Of the other 13, `@molstar/plugin-extension` is React wiring, not a feature: 12
remain. They go in three bundled lanes, each through the extension host's places (`extensions.md`), lazy, with a stub:

| Lane | Model | Extensions |
|---|---|---|
| **EXT-DATA** (data sources and formats) | strong | PDBe, RCSB, wwPDB, Zenodo, G3D, backgrounds |
| **EXT-ANALYSIS** (annotations and analyses) | strong | DNATCO, SB-NCBR, ANVIL (membranes), model export, kinemage |
| **EXT-PAE** (Model Archive and the PAE) | Sonnet | the PAE items carried since slice-3 (the secondary tone, the faint diagonal, the legend's names, the glyph); debug helpers |

Each Prism-tied extension (anvil, model-export, kinemage, zenodo and the others with a `prism-*` export) keeps its Prism
part untouched until slice-7.

## Stage 3: the rest

| Lane | Model | What |
|---|---|---|
| **HOSTS** | strong | the hosts: embedded, the custom element, URL parameters, accessibility; `models.session.summary` with Home |
| **V5-GAPS** | Sonnet | `packages/struct/TODO.md`'s v5 gaps: v5's state actions as commands (Add Trajectory, Boxify, Explode, Unwind assembly, the bounding box, theme strength), Snapshots' gaps (a thumbnail on Add, play on load; the state server's list, fetch and remove cut: the viewer has no state server), Sequence's gaps, Animation's (Unwind assembly, Spin, state interpolation) |

## Stage 4: the docs

| Lane | Model | What |
|---|---|---|
| **DOCS** | strong | Struct*'s docs pages in Storybook (`Struct*` › Viewer › Docs), as Seq* (next)'s `docs/` pages do it (the author, 2026-12-01: "we should also write struct* > viewer > docs in storybook to go over the principles, features etc; similar to how seq* (next) does it at the end of this slice (maybe stage 4? )"): an introduction (what Struct* is, its packages, three readers: people, agents, other apps); the principles (from the scaffold's principles and `design/ux-principles`, as the product follows them); the features (what is built, from `design/features.md`, each linked to its view's stories); the concepts (the plugin, commands, transactions, the scene, selection, looks); extending (the extension host, its places, lazy stubs); embedding (the hosts); performance (the budgets and how they're measured). Written from the specs, never copied: a page cites its spec section; live examples where a story already shows the thing. After stage 3, so it describes what slice-6 built. |

Then the measurements at full size with the edge cases' outcome column (carried since slice-4), and the wide run
(`merge-checks.mjs --full`) at the close.

## Gate 0 (the author)

1. ~~The lanes and stages~~: as listed (the author, 2026-12-01: "Yes, as listed").
2. ~~The extensions~~: all 12 in (the author, 2026-12-01: "Yes, all 12").
3. ~~SEQ-LOCI~~: out of slice-6, a separate PR with its own review (the author, 2026-12-01: "let's wait for this. will make this as a fully separate PR. this is a big change and need careful review.").
4. ~~The fold-back merged~~: done at slice-5's close ("merge the fold-back as recommended").

## Done when

- Every `review.md` entry fixed (a test red on its parent, or the look), cut by the author's word, or carried with a
  reason.
- The quick lane under its budget at every merge; the merges' checks scoped; the wide run green at the close.
- Every extension the author keeps works in the composed app, lazily, with its stub.
- Slice-7 can delete Prism without touching a Struct* file.

## Not in this slice

- **The sequence loci** (`review.md` › unobserved residues' hover): a model change, its own PR with a careful review (the
  author, 2026-12-01: "let's wait for this. will make this as a fully separate PR. this is a big change and need careful
  review."). Until it lands, an unobserved residue has no hover event, label or selection (the author: "this means no hover event for unobserved residues yet"); SEQUENCE-2 adds no stand-in for it (a band-only label would be a second path to replace). The band's other items, the grey background of unobserved residues among them, don't wait on it.
