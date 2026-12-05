# Brief: the drafts amended with Gate 0's answers (four lanes)

Model: strong (design). Base: the working tree of `struct-viewer` (shared checkout, the other lanes at work). One lane
per group of drafts, all at once; edit only your lane's drafts (and only the files listed under it). Do not stage or
commit.

## Why

Gate 0 is answered ([../gate-0.md](../gate-0.md), its header): "ok, go as recommended and we amend as needed once this
actually runs. when in doubt, generally go with "configurable" route." The drafts are promoted into `design/` next, so
each must now say what is decided, with no open question left in it, and agree with the mocks and the author's later
words.

## Read first

1. [../gate-0.md](../gate-0.md), whole: every item names the drafts it changes ("Changes:", "Update:", the gaps' and
   drift's draft names).
2. `../../../sources/author/README.md` (the author's words; Decisions; from "Mocks, batch 1" on).
3. Your drafts, whole, and [../drafts/README.md](../drafts/README.md) (the names settled across the drafts).
4. The method's design template, `../../../../_method/design.md`: the sections a draft becomes at promotion (Intent,
   Precedents, Decision, Defaults with its mock, Configuration, Rejected alternatives, Consequences, Tensions,
   Self-check, In the specs).

## What each lane does to each of its drafts

1. **Every gate item that names the draft** (Already answered, To decide, the `@molstar/ui` table, Gaps, Drift): the
   decision written into the draft's text where it belongs (its Decision, Defaults, Configuration, Consequences), as
   what is true, never as "Gate 0 decided" history. A gap: the missing command, model, field or value added. Drift: the
   draft's text changed to the decided one.
2. **Configurable when in doubt**: where the recommendation picked one option among reasonable ones (a default, a
   behaviour a host or a person may want otherwise), the pick becomes the default of a row in the draft's Configuration
   table (`config.<area>.<item>` for the plugin, `viewerSpec.<area>.<item>` for the default UI, the draft's existing
   naming), the others its values, with a one-line why. Not for decisions of shape (one `Target`, one command
   definition): those stay one way.
3. **The Gate questions section** goes: each question is now decided in the text. If one cannot be decided from the
   sheet (the sheet missed it), keep it in a short **Open** list at the end of the draft with your recommendation and
   say so in the report.
4. **Ids stay**: feature (`F-…`) and edge-case (`EC-…`) ids and command ids are cited, not renumbered. A new command
   goes into commands.md's list (lane 1) — other lanes name it in their report under "for lane 1"; a feature row or edge
   case to add or amend goes to lane 4 the same way ("for lane 4"), unless the gate item already names it (lane 4
   applies those).
5. Keep the drafts' voice: terse, a rule and its reason, the author's words quoted where they set something. Never name
   the earlier Mol\* viewers (the scaffold's invariant: features are invariants).

## The lanes

1. **Plugin API**: `commands.md`, `composition.md`, `plugin-context.md`, `packages.md` (with the `@molstar/ui`
   additions table: each row's decision, built or a slice), `events.md`.
2. **Interaction and the scene**: `selection.md`, `interaction.md`, `ux-principles.md`, `scene-model.md`, `themes.md`,
   `presets.md`.
3. **The UI**: `views.md`, `visual-language.md`, `extensions.md`, `storybook.md`, `markdown.md`.
4. **Data and the catalogs**: `canvas.md`, `session.md`, `formats.md`, `security.md`, `persistence.md`,
   `reporting.md`, `features.md`, `edge-cases.md` (every row the sheet names; the rows the other lanes report go in
   after them, by the orchestrator).

## Checks (your proof)

From the repository root, after `git add -N` is NOT used (the checks read the index; the orchestrator stages):

```sh
node .scaffolds/_method/_checks/links.ts
grep -n "Gate questions" .scaffolds/struct/execution/foundations/drafts/<your drafts>   # none
```

and for each of your drafts: every gate item naming it, listed in the report with where it went (section) or why not.

## Report

Per draft: the gate items applied (ids) and where; the Configuration rows added; anything left **Open** with its
recommendation; "for lane 1" and "for lane 4" lines; contradictions between the sheet and a draft you could not settle.
