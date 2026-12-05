# Designs

One file per topic. A design says what is true and why: intent, precedents, the decision, defaults, rejected
alternatives, consequences, tensions (§design-first), from the method's [template](../../_method/design.md). No status
field: what is here is agreed; drafts live in `execution/<work-id>/drafts/` until the authors agree them. A design
that adds something drawn has a **Defaults** section with its mock (`Design/Mocks/` in `packages/ui`'s Storybook,
§interactive-mocks), or its component's story once the behaviour lands and the mock is deleted.

**Invariant from the app layer**: every design says what `@molstar/ui` is and does, in names a third app with a
different domain reads right; an app's use of a mechanism stays in the app (manifest, §app-invariant, §own-terms).

| Design | Covers |
|---|---|

None agreed yet: the first work's drafts are at its gate (`foundations`).
