# Designs

One file per topic. A design says what is true and why: intent, precedents, tensions, the decision, rejected
alternatives, consequences (§design-first), from the method's [template](../../_method/design.md). No status field:
what is here is agreed; drafts live in `execution/<work-id>/drafts/` until the author agrees them. A design that adds
something drawn has a **Defaults** section with its mock (`Struct*/Viewer/Design/Mocks/`, §interactive-mocks).

**Invariant**: features, behaviors and edge cases are written as what the viewer does, never as what an earlier viewer
did; earlier viewers are not named here.

**Headless first, composable always**: every design says which of its parts are the plugin's (headless models,
managers, commands) and which are the default UI's (views over them), and how a spec leaves the part out.

| Design | Covers |
|---|---|
