# Inventory: what a host that is not a structure viewer still wires or draws itself

Needs found by hosting Seq\* in an app whose objects are its own (not a structure viewer's) and whose sequences show in
a short band, each restated as Seq\*'s own and read against `master`'s code (2026-12-10). Verdict: **there**,
**partly**, **missing**, or **not Seq\*'s**. "Asked by" is the arrangement the need comes from, in Seq\*'s words. "In" is
Gate 0's question 1.

| # | Need | Asked by | On master | Verdict | In |
|---|---|---|---|---|---|
| S1 | **A link to a host's own objects**: the structure link's mechanism (hover, selection and focus both ways, echoes suppressed, a size gate, maps waiting for their description sent again) over a host's own target type, the host giving the two maps between a Location and its targets (one to many and many to one); `linkStructure` one caller of it | a host's selection and hover in step with Seq\*'s, written once | `linkStructure(viewer, side, options)` (`viewer/src/link-structure.ts:100`): targets are Locations on units (`StructureTarget`); the structure-specific parts are `toUnits`, `fromUnits` with the shown systems, `complexes` and `ligand` (`:122-161`); the rest reads the viewer's models only | partly | yes |
| S5 | **A section folded to one line**: its name, range and lit item inline, one lane, a fixed height, so two sections fold independently in a short band | two sections in a band, each folding to one line | track groups fold to one row with a summary (`lanes: 'one'`), the header in the label column, tracks layout only; no section-level fold | partly | yes |
| S7 | **A small ring beside the linear section it leads**: at the section's height to its left, no title or labels, its window an arc a press or a drag moves | a genome's ring and its region in one band, the tracks to its right | sections stack top to bottom (`core/src/render/tracks.ts:414-432`); a ring's diameter its width or its `height`; `labels: 'outside' \| 'none'`, `center: 'title' \| 'none'`; the window drags on its rim (`viewer/src/behaviors/window.ts`), a press on the ring begins nothing | missing | yes; **cut** 2026-12-10 after GATE 2: two views, the application's layout and link (plan, Re-plan) |
| S4 | **Feature tracks by region at a genome's scale** | indexed files read by region, never whole | the indexed BED, GFF and VCF runtimes and bigWig over BGZF and tabix, levels answered as densities above level 1 (core spec, Region reads) | there (the TODO's region-read follow-ups) | no: there |
| S6 | **Values that follow a host's signal without reopening the source** | series tracks whose cursor is a host's playhead | `OpenedSource.changes` reopens on the next frame (viewer spec, Host updates); a spec patch recompiles the touched entries | missing | no: a data-store question (a source's values changing in place against tiles and levels), carried to the TODO with its trigger |

## Dropped, and why

- **A ring drawn with no ground around a host's picture** (S2) and **the screen geometry of a Location** (S3): no ring
  is laid over a host's picture; the ring shows in the band only (S7).
- **A colour ramp along a coordinate for a rings layer** (S20) and **rings labels without item clusters** (S8): no ring
  is a placed view; the small ring draws no labels (S7's default).

Not Seq\*'s: the map between a place on a sequence and a thing of the host's (the host's, given to S1's link); the
words of a hover card; which tracks a document has (the host's, on the ports as they stand).
