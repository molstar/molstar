# Plan: slice-8

The loop is `loop.md`, filled from the method's [template](../../../_method/loop.md) as this plan's first item (slice-7's
loop as it stands, its fold-back applied); the items are [checklist.md](checklist.md).

Work id `slice-8`. Three corrections of shared parts, from an app that lays out a narrow status line and a docked column
beside its stage (the graphics scaffold's sources, U1, restated here as the package's): the status's task words shrink
with an ellipsis rather than being cut mid-word by the line's clip; the stage's compact layout follows the area it has
beside a docked column, not its whole width; the cut-text tip spaces a label and its words. Each fixes the shared
pattern, never one view. One draft, [drafts/corrections.md](drafts/corrections.md).

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `foundations` to `slice-7` (closed) | designs to what a dense app composes | each with its record |
| `slice-8` | corrections | task words that shrink; compact by the free area; a tip's words spaced |

## The designs

| Design | Lanes |
|---|---|
| [shell](../../design/shell.md) (the free rectangle; compact) by [drafts/corrections.md](drafts/corrections.md) K2 | FIXES |
| [components](../../design/components.md) (cut text) by [drafts/corrections.md](drafts/corrections.md) K1, K3 | FIXES |

## How this work runs

- Slice-7's loop as it stands; one lane, fast; the look at the gate in the stories and the struct viewer, light and dark.

## Done when

- K1: a status line narrower than a task's label and words shows the label's first word and the words ending in an
  ellipsis at a word's end (a story and a browser-tier case measuring the parts); nothing cut mid-glyph by the clip.
- K2: a stage beside a docked column whose free rectangle is narrower than `compactWidth` is compact while the stage's
  element is wider (a quick model test and a story); undocked, as today.
- K3: a cut tip over a label and words reads "label words" (a space between parts that touch), never "labelwords" (a
  jsdom test of `shownWords`).
- The checks pass: the repository's and the instance's.

## Gate 0

1. **K2's measure**: compact by the free rectangle's width (`ShellModel.free`) where the stage is under a shell, by the
   element's width otherwise. **Recommended**: yes.
2. **Public API, K2: `StageModel` takes the width it is compact by** (`setFreeWidth(px)`, or the stage view reading the
   shell's free rectangle where composed with one). **Recommended**: the view reads it (no new method); a stage without
   a shell as today.
3. **K1's rule**: the task's words shrink (`flex: 0 1 auto`, `min-width: 0`, ellipsis) after the label's first word.
   **Recommended**: yes; status, section 2, amended.
4. **K3's rule**: parts joined with a space where no whitespace separates them. **Recommended**: yes.

## Testing strategy

- Quick: the stage model's compact by width; `shownWords` in jsdom. Browser tier: the status line's parts' boxes at a
  narrow width (loop, Seeing it). Stories: the status line narrow; a stage beside a docked column.

## Stages and lanes

### Stage 0

- The loop filled; the draft and this plan agreed at GATE 0.

### Stage 1

- **FIXES** (`briefs/fixes.md`, fast): K1–K3. GATE 1: the look in the stories and the struct viewer, light and dark.

### Last stage

- The novice pass is not needed (no new part); FINALIZE.

## Measurements

None: no bundle grows past a few lines of CSS and code.

## Order and parallelism

One lane; the graphics and core slices may run beside (no shared file).

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, `packages/*/package.json`, `.v6/changelogs/`, `packages/ui/TODO.md`, this work folder.

## Known risks

- K2 changes when every app's stage folds its toolbar: the apps that compose a stage under a shell found by a search,
  each checked at the gate.

## Out of scope

The status line's layout beyond the task's words.

## Briefs to write

FIXES written; re-read at GATE 0.

Re-planned 2026-12-12: no fold-back at this slice's close; its `foldback.md` records the decision alone (the author:
"i think we can skip foldbacks for this run; this is fairly routine stuff").

Gate 0 answered 2026-12-12 as recommended, questions 1–4, the drafts agreed: the author, 2026-12-12: "yes, continue with all the work planned here; this should not need my supervision; i will go
though it in the end"). Each answer stands for the
author's review at the end; a lane that finds a recommendation wrong records it in the findings and takes the
smaller change.
