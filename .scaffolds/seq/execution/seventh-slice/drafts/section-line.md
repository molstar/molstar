# Draft: a section folded to one line (amends track-groups)

Amends [track-groups](../../../design/track-groups.md): a section folds as a group does. Need S5
([inventory](inventory.md)).

## Intent

A host with a short band (two or three sections over a picture) shows each section as one line and opens the one the
person works in, without swapping view specs.

## Precedents

- This package's folded group: taken, its row (a chevron, the label, a count) and its one-lane summary.
- IGV's collapsed track and Ensembl's compact view: taken, one fixed-height line with the name inline.

## Decision

- **F1. A folded section** (`section.collapsed?: boolean`, session state as a group's fold): drawn as one row of
  `rows.line` px (default 24): at its start the chevron and the section's name, its visible range and its lit item
  ("TP53 · 7.66–7.69 Mb · R175H"), inline over the row (not in the label column), then a one-lane summary of its first
  track (`lanes: 'one'`, a values track as a strip), as a group's summary. A press on the chevron (or Enter on the
  header) opens it; the header menu's Fold folds it. The tracks layout and the text layout only; a rings section
  ignores it (no line form of a ring).
- **F2. Its height fixed** while folded, so two folded sections fit a band of `2 × 24` px.

## Defaults

24 px, the name in the body type, the range and the lit item muted. **Mock**: `Design/Mocks/Folded sections` (three
fake sections in a 72 px band, one opened), played at GATE 1.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `section.collapsed` | false | | |
| the line's height | 24 px | a group's folded row | |

## Rejected alternatives

- The host swapping between a full and a one-lane spec: loses the section's scroll and history.

## Consequences

- The language gains `section.collapsed` (with G1's, `0.12.0`); the folds are session state as groups' are.

## Tensions

- An inline header over data versus the label column: inline, because a folded line has no rows to label.

## In the specs

| Decision | Where |
|---|---|
| F1, F2 | core › Track groups |
