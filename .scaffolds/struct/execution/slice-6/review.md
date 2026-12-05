# Review: slice-6's Gate 1

The author's look at stage 1 merged (TESTS, PATTERNS-2, SCENE-FORMS, TESTS-2, SEQUENCE-2, PLAYBACK; `5fabae2f4`). The
author, 2026-12-01: "collect it, there will be more". Collected first; once the look is done, every entry gets a
category and a decision: **here** (a Gate 1 fix lane, FIX-1) or **later** (a later stage or slice-7).

Entries as `feedback.md` › How to add an entry:
`- <where> — saw: <what> — expected: <what> — <blocker | major | minor | polish> [— <screenshot>] — decision: <here | later | open>`

## Entries

### Scene

- Scene › Extras › Unit cell, the inspector — saw: a second "Unit cell ▾" fold under the header row "Unit cell I 2 2 2",
  its properties inside it ("why does the unit cell get a 2nd sub-menu?") — expected: the properties right under the
  header; the cause: `OtherInspector` (`views/scene/scene-other-rows.tsx` ~495) wraps every other row's body in an
  `Expandable` titled with the row's label (the tree row's fold, `rows.fold`), so every extension's row shows it too;
  the fold stays on the tree row's inline body only — minor — decision: here (FIX-1) — fixed `93f1d42e7`
- Scene › the inspector (1RB8, Sequence picked) — saw: the inspector's body stops about a third of the pane above its
  bottom: "Ruler" cut off under a fade, a blank band below it to the pane's end; the chains' list scrolls inside it
  with its own bar; Style (Tracks | Text) not in view (scrolled out above the chains, or missing); the author: "the
  scene panel still has broken layout :///" (still: slice-5's Scene layout entries) — expected: the inspector fills the
  pane below the tree to its bottom, one scroll for its body (the chains' list grows with it, or is capped by a shared
  rule, not a fixed height), its first row (Style) in view when picked — major — decision: here (FIX-1) — fixed `93f1d42e7`

### Sequence band

- Sequence band › the ruler, the chain name — saw: "A" (bold, on the numbers' line since SEQUENCE-2) still a few px
  from the band's left edge, in both Text and Tracks ("why is the A so close to the edge still") — expected: an inset
  like the numbers' and the letters' (the band's own padding, one token), not flush with the edge — minor — decision:
  here (FIX-1)
- Sequence band › a chain shown once for its copies ("A ×60 · copy 1", 1RB8-like assemblies) — saw: a hover or a
  selection on the band marks only copy 1 on the structure (one small patch on a 60-copy capsid) — expected: when the
  band collapses the copies into one row, its hover and its selection mark every copy it stands for (decided, the author: "selection too, mark
  all copies"), through the link's loci (the author: "if we are showing all copies collapsed into 1 in the seq viewer, maybe we
  should highlight all of them?"); "Every chain apart" keeps one copy a row — major — decision: here (FIX-1) — fixed `93f1d42e7`

- Sequence band › the feature tracks (secondary structure, and the like) — saw: helices fill the track's full height,
  flush with its top and bottom edges (the strands' arrows and the coil line centred), in Tracks and when zoomed in —
  expected: a vertical inset in every feature track, one value shared by the tracks (Seq*'s track layout, a token), so a
  block sits inside its track as the letters sit in theirs — minor — decision: here (FIX-1) — fixed `93f1d42e7`
- Sequence band › the ruler, the hover mark (the blue tick on the ruler's rail) — saw: it appears where the pointer first
  enters the band and stays there while the pointer moves along; it moves only after the pointer leaves and comes back
  in — expected: the mark follows the hovered position at every move, and goes when the pointer leaves — major —
  decision: here (FIX-1) — fixed `93f1d42e7`
### Export

- Export › Image & animation › Image, the preview's crop controls — saw: Auto-crop, Crop and Reset crop float over the
  preview's top-left, over the picture and the crop box's handles; the preview sits to the right of its well with a
  blank strip on its left — expected: the crop buttons outside the preview (a toolbar row above or below it, never over
  the selection), the preview centred in its well — minor — decision: here (FIX-1) — fixed `93f1d42e7`
- Export › Image, cropping's logic — saw: the three buttons' logic "just broken and doesn't make sense" (the author) —
  expected: v5's model (`plugin/ui/src/viewport/screenshot.tsx` `CropControls`, the screenshot helper): **Auto-crop** a
  switch, "Auto-crop On/Off" (on: every render crops to the content; the box follows); off, **Crop** crops once to the
  content now (the helper's `autocrop()`), and **Reset crop** (shown only when the box isn't the full frame) restores
  the full frame; dragging the box's handles sets a manual crop; each change one step; the switch, the buttons and the
  box always agreeing, the exported image the box shown; the controls in a row below the preview (the entry above) —
  major — decision: here (FIX-1) — fixed `93f1d42e7`

### Found by FIX-1 (not the author's; decisions open)

- Export › Image, crop in the Light theme — saw (FIX-1's look): Auto-crop and Crop find no content: the look's
  `background.color` is 0 but the export's picture comes out white, so `contentBox` sees the whole frame (the viewer's
  `#contentCrop` and the plugin's `render.ts` `crop: 'auto'`); the image pass seems not to read
  `renderer.backgroundColor` — likely an engine change (the author's word) — expected: crop finds the content on any
  background — major — decision: open
- Sequence band › Every chain apart, the rulers — saw (FIX-1's look): no chain names on the rows' rulers (one section a
  unit); chain D's short ruler ticks read "1.7999999999998" — expected: each row's chain name as in the collapsed rows;
  ticks on whole residue numbers — minor — decision: here (FIX-1's round) — fixed `93f1d42e7`
