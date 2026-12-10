## Seq\* (next): a host's own objects, folded sections, a ring beside its region

- `linkHost` (`@molstar/seq-viewer/link-host`, also in the headless entry) links a viewer to a host's own objects through
  two maps the host gives (`toHost`, `fromHost`, an optional `same`), with the structure link's guarantees: the hover's
  owner, echoes by value both ways, one selection message a frame, pending targets sent again, a stale hover dropped,
  clearing at either end. `linkStructure` is built on it (`structureMap`), unchanged outside.
- A section folds to one line (`section.folded`, language `0.12.0`): 24 px with the chevron, the section's name, its
  range in view and the lit item over a one-lane summary of its first track; the fold is the reader's (`section.fold`,
  the chevron, Enter, the section menu's Fold), the spec's `folded` the opening state.
- A rings section can lie beside the linear section that follows its window (`section.beside: 'start'`,
  `height: 'follower'`, language `0.12.0`): a small ring at the start of that section's band, its diameter the band's
  height, the tracks after it, no title or labels unless the section sets them. A press on the ring centres the region
  there, a drag on its window arc pans it, its ends resize it; `seq.lang.section.beside` warns where nothing follows the
  ring.
