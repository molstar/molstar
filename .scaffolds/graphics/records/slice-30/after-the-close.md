# slice-30: the last fixes, reviewed after the close

What [structure-themes.md](structure-themes.md) left unseen: the fixes of its fourth review (`355b3badf`), timed and
reviewed.

## Asked

- "Yes, time the themes and review that commit"
- "Yes, apply the fixes, then review the new lines"
- "Yes, use the simpler version"

## Decided

- Whether anything is left to read of a property is asked of one function (`CustomModelProperty.isToAttach`), not told by
  the values. Two sequence tracks had a rule of their own and described each other again without end, where one file of a
  structure had no report.
- What a property goes back to when a node no longer names it is read from the state tree: what a node still names for
  the same values, else the default. Not a list of who set what last, tried first: it missed a structure that had shown
  another's model, and values that frames or models share otherwise than by model.
- What was asked in vain is kept with the props it was asked with, for the model and, where the file failed, for the file
  (`packages/model/_spec/properties.md`). A file that failed alone is not asked again for a minute beside one that has
  values.
- A metric is taken only if it is of the theme's kind. Not by comparing it with the first file's, tried first: it threw
  for a component without atoms. A metric of no kind is never offered, and no longer colors.

## Delivered

| What | Commits | Verified by |
|---|---|---|
| three faults of `355b3badf` fixed: the endless loop of two tracks, an undo that reset another structure's property, a second file colored by another metric; smaller ones of the same lines | the one with this record | tests that fail on `d1d1fbe2e`; faults planted in the new lines, 27 of 28 seen (the last is a guard for a state no test reaches); the quick and medium tests of the affected packages |
| the themes' time | none | the 238k-atom ribosome: no theme slower than before `355b3badf`, pLDDT and QMEAN not slower than at `d1d1fbe2e`; the colors alike |

## Learned

- Three rounds on the same lines: each fix that added a rule or a memory made the next fault, each that took one away
  held. The state tree and the property's own store already knew what was being written down a second time.
- Two tests passed by accident with stand-ins that were no models: one looked for "not read" and met "Cannot read
  properties", the other checked a name that any message has. A test of a failure checks its whole reason.
- The last look of the reviewer was at its own findings and the lines that replaced them only: one fault, no new round.

## Left open

In `packages/graphics/TODO.md`, "Color and size themes".
