# State: guides for agents   (updated 2026-12-24)

Branch: `struct-polish-261224`

## Where it stands

The scope is set ([plan.md](plan.md)); nothing built but SELECT: the distance fix, PyMOL's gaps, errors that say what to write, the page `pymol-selections.md`
whose table is run as a test.

## In progress

- Building, at the author's word: the talk goes along with it ([rulings](drafts/rulings.md)). MVS-PAGE (K1 to K3 of
  [cdn-and-call.md](drafts/cdn-and-call.md)) is built and reviewed: seven failures
  ([reviews/code-mvs-page.md](reviews/code-mvs-page.md)); its design is revised
  ([drafts/page-document.md](drafts/page-document.md)), read twice, built; reviewed: ten failures in a fix lane; SPECS after it is read again. ERRORS and the fault K0 are built.
- The selection languages and errors: reviewed, nine failures fixed and checked again ([reviews/code-select-errors.md](reviews/code-select-errors.md)).
- ASK-TASKS' draft follows the new shape; not read by a reviewer since.
- The talk: `storybook/src/guides/`, one page, a live lesson on 1CBS beside the slides. Its code is still the proposed one.

## Next

1. SPECS (`mount` with MolViewSpec, the click), then PARTS-1; the talk's steps move onto the example as each lands.
   The recommendations the building follows can still be changed by the author: a page keeps what it did not make; Mol\*'s
   look for a bare structure, parts beside it add; every copy for shows and colors, the first for labels, distances, focus.
2. Asked for when due, not part of the gate: anything outside this repository (npm, GitHub, molstar.org, other projects); a person
   who runs PyMOL, VMD and ChimeraX once.
3. CDN-1 when a lane is free: it needs nothing else.

## Not here

Runs with agents: tested later, independently, from another angle (the author, 2026-12-24; [rulings](drafts/rulings.md)).

## Blocked

Nothing.
