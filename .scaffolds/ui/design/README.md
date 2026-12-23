# Designs

One file per topic. A design says what is true and why: intent, precedents, the decision, defaults, rejected
alternatives, consequences, tensions (§design-first), from the method's [template](../../_method/design.md). No status
field: what is here is agreed; drafts live in `execution/<work-id>/drafts/` until the authors agree them. A design
that adds something drawn has a **Defaults** section with its mock (`Design/Mocks/` in `packages/ui/core`'s Storybook,
§interactive-mocks), or its component's story once the behaviour lands and the mock is deleted.

**Invariant from the app layer**: every design says what `@molstar/ui` is and does, in names a third app with a
different domain reads right; an app's use of a mechanism stays in the app (manifest, §app-invariant, §own-terms).

| Design | Covers |
|---|---|
| [independent](independent.md) | every part alone and none knows an app: the layers one way, one action shape, the command core, one drag, one floating part, one rule for cut text, the shell as a core with parts |
| [docking](docking.md) | what the layout expresses (the main area, the region, the docked tree, edge containers, groups, windows, hidden), chosen views and locks, one operation for every move, the drag's guides and preview, Move to, undo |
| [shell](shell.md) | the main area beside or under the parts and the free rectangle, folding in place, the toolbar line, views placed on the stage, homes, the chrome slots, late registration, sections with a count, keeping the layout, bands, resets and named layouts |
| [menus-and-selection](menus-and-selection.md) | one context menu by kind, one selection grammar in every list and how it is drawn, the selection bar, find in the command menu, a pick along a path |
| [keys](keys.md) | contexts the app names, the Escape ladder, the chord rules public |
| [components](components.md) | the smaller parts every app composes (C1–C14) |
| [domain-words](domain-words.md) | an app's named glyphs registered, SNFG's symbols in the app, a domain's label words from the app, the stage's stand-in in generic words (W1–W5) |
