# Plan: slice-9

The loop is `loop.md`, filled from the method's [template](../../../_method/loop.md) as this plan's first item; the
items are [checklist.md](checklist.md).

Work id `slice-9`. Small gaps of shared parts, each fixed in the pattern: commands that say they are unlisted or repeat
(N32, N33), fields, rows and lists that line up and show what they hold (N34–N37), a status line with room for its words
(N38, N39) ([sources](../../sources/README.md)).

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `foundations` to `slice-7` (closed) | designs to what a dense app composes | each with its record |
| `slice-8` | corrections | task words that shrink; compact by the free area; a tip's words spaced |
| `slice-9` | small gaps | N32–N39 |
| the stage's work | the stage's slots and tools | N40–N45, designs and mocks first |

## The designs

| Design | Lanes |
|---|---|
| [keys](../../design/keys.md) and [menus-and-selection](../../design/menus-and-selection.md): N32, N33 | PARTS |
| [components](../../design/components.md): N34–N37 | PARTS |
| [shell](../../design/shell.md): N38, N39 | PARTS |

## How this work runs

- **A lane is an area, not an item**: one agent holds the files its items share, takes them in the order below with a
  commit each, and is resumed for the area's next work while warm. Why: the items read the same code, and an agent an
  item would read it again each time.
- **At most three lanes at once** across the packages, wide runs one at a time (the loop's Measuring).
- The lane is reviewed whole, once, by a fresh agent; each new test is shown failing on the item's parent.
- **PARTS is one lane**: the runtime, the styles, the stories and the browser tier are one context, whatever the part.
  The same agent takes the stage's work after it.

## Done when

- N32: a command with `listed: false` is in neither the menu's browsing, its search nor its suggestions; its key, `run`
  and the keys help as today.
- N33: a command with `repeats: true` runs at each repeated keydown; every other drops it.
- N34: an empty field shows its `placeholder`, muted, never read as a value.
- N35: a generated row and a `Row` beside it start their values at one x and share a baseline; a note lies under its
  value (the browser tier, two widths).
- N36: `openGroups` opens the groups it names; `placement="below"` never covers the field.
- N37: a tree scrolled away from its selected row keeps its scroll when a menu closes over it; Tab into it rings the
  selected row as today.
- N38, N39: a cut message's tip says it whole, then "Show log"; the status takes its share before the chips, and nothing
  in the row overlaps at 800 and 1440 px, each beside a docked column.
- Each part's `_spec/` says its rule; the checks pass.

## Gate 0

1. **N32: `listed?: boolean` on `CommandDefinition`**, or the menu leaving out `effect: 'transient'`. **Recommended**:
   the field: an effect says what runs beside it, not who may see it.
2. **N33: `repeats?: boolean`**, off by default. **Recommended**: yes; refused while the command's run before is in
   flight.
3. **N36: `openGroups` and `placement` on `Select`**, over the field as today by default. **Recommended**: yes.
4. **N39: which side yields first**: the chips, then the status, never the corner. **Recommended**: yes.

The package is unreleased: none is a break.

## Testing strategy

- Quick (jsdom) for N32 to N34, N36, N37. The browser tier for N35, N38, N39. A story for each changed part.

## Stages and lanes

### Stage 0

- The loop filled; this plan agreed at GATE 0.

### Stage 1

- **PARTS** (`briefs/parts.md`, fast; its review strong for the command fields): N32, N33; N34 to N37; N38, N39. GATE 1:
  the look in the stories and the struct viewer, light and dark.

### Last stage

- FINALIZE. No novice pass: no new part.

## Measurements

None.

## Order and parallelism

PARTS beside READERS and CANVAS: no file shared.

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, `packages/*/package.json`, `.v6/changelogs/`, `.v6/plans/breaking-v6-changes.md`, the package's
`TODO.md`, this work folder.

## Known risks

- N35 and N39 move pixels in every app that composes them: each looked at at the gate.

## Out of scope

N40 to N45: each adds something drawn or a contract, with a design and a mock of its own.

## Briefs to write

PARTS, after GATE 0.

Re-planned 2026-12-14: one pull request for this work and its siblings in the other scaffolds (the author, 2026-12-14: "ok, i am thinking we leave STORE and "clip unions and handles" for later and we do rest in a
single PR?"). The stage's work
(N40–N45) joins this one as its Stage 2, by PARTS resumed: a draft and its mocks first, agreed by the author before
any code.

Gate 0 answered 2026-12-14. Gate 0 taken as recommended on every question, on the author's "ok" to starting with the recommended answers; each answer
stands for the author's review of the pull request, and a lane that finds one wrong says so in the findings and takes
the smaller change.
