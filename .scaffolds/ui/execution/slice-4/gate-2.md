# Gate 2: the look, and what reaches the apps

Every lane is merged on `ui/scaffold` (ROWS, LEGEND, LIST, TREE, PLAYBACK, FORMS, DOM, CARRIED, WORDS), each reviewed
by a second agent before its merge (twice where its fixes were large) and every confirmed finding and every plausible one
found real fixed with a test. Played before this sheet: the stories (Segmented/Narrow at 320, 200 and 120 px, Tree/
Cascading eye, Shell/Rail Changed, Legend/Acting, List/Grouped) and Struct\*'s viewer with a pasted structure (1024 and
800, dark and light; the scene tree by arrow keys; the inspector's strip cartoon → spacefill, its size theme Physical);
`test:browser` on the merged tree (a row's focus +2.75 ms over a button's, the budget 4). Each question has a
recommendation.

## What plays as built

- A strip narrower than its segments becomes a select of the same options (200 and 120 px), its label above; the stage
  chip's strip never does.
- A parent's eye reads hidden when anything under it is; one press shows all, one call to the app.
- The changed mark on a view's tab and its rail button; a hidden view's dot cleared when it shows.
- Struct\*'s inspector at 800: the strip, swatches and quick rows fit; light and dark.

## Questions

1. **Struct\*'s timeline rows** (PLAYBACK): a position now reads "0.4 s / 2.0 s" (each number with its unit, through
   the default `format`), where it read "0.4 / 2.0 s"; a counted row narrower than 170 px shows its speed as the
   chevron alone (its fixed parts cannot fit a docked group's least width). **Recommended**: keep both.
2. **`format` and a durationless row**: its elapsed time and step count keep their labels (`labels.elapsed`,
   `labels.stepCount`), not `format`: they are durations and counts, not positions. **Recommended**: as built.
3. **jsdom and the nesting** (CARRIED): jsdom refuses a nested rule whose selector does not begin with `&` (22 of 58
   generated modules), so the tests' computed styles miss those rules; the message is filtered by its sheet. Writing
   the nesting flat in the generator makes every rule parse, at +6.4 kB minified on the shell view (+0.2 kB gzip) and
   27 tests reading the nested text changed. **Recommended**: keep the filter now; a follow-up flattens the sheets the
   test setup adopts only (the shipped CSS unchanged), so the tests see every rule.
4. **Domain words in the package's own API** (WORDS): `icon/molecular.ts`, `SnfgGlyph`, the stage's molecular
   placeholders and `forms/labels.ts`'s PDB words are in `@molstar/ui`; about 1430 lines of tests and stories carry
   domain fixtures. **Recommended**: not this slice; a design item for the next (each moved to the app layer or made
   generic, with its callers), the fixtures rewritten when their files are next touched.
5. **A view folded at start builds its body when first shown** (DOM, C10 as designed): Struct\*'s views do no work at
   build that the app needs before they show (the review searched). **Recommended**: as built.
6. **Look items to FIXES**: a narrow strip shows its full line, past its box, for the moment before its select loads
   (a cold first paint; keep it clipped while pending); the cascading eye's story cuts its last row; with the items
   already in `fixes.md`. **Recommended**: FIXES.

## Answered

Agreed 2026-12-06 as recommended (the authors: "Yes, as recommended"): the timeline rows and a durationless row as
built; the jsdom filter kept, a follow-up flattening the test setup's sheets only; the package's domain words a design
item for the next slice; a view folded at start built when first shown; the look items to FIXES.
