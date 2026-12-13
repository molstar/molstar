# Fixes: slice-6's small findings

## Open

From the authors' GATE 1 look (2026-12-07), Struct\*'s viewer with a structure loaded:

- The selection's words say only a count ("16 residues": the hover card, the bar, the panel): the ranges, then the
  count (the authors: "Ranges, then count"): fixed by FIXES (`2ecc98085`).
- Clear selection drawn `x`, read as close: `square-dashed-x` (the authors): fixed by FIXES.
- v5's selection queries gone: a "Queries" button at the top of the Selection tab opening the command menu on them
  (the authors: "maybe "Query" (or Queries) menu? and it opens up the command menu?"): fixed by FIXES.

## Done

## Carried

- From FIXES' re-review, small: the hover's count of a residue with two variants (the target's count) can differ by
  one from the bar's; a keyword name with no usable character logged as a taken key; a residue query enabled for a
  model's chain an assembly leaves out; nothing redraws the selection's words when the numbering config changes (no
  event for it).

## Fixed
