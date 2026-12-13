# Plan: foundations

The items are [checklist.md](checklist.md); the current state is [state.md](state.md).

Work id `foundations`. Before any code: what `@molstar/ui` gains as a shared base for every app (its layout and
docking, its shell over or beside a main area, its stage's chrome, its menus, selection and keys, its components),
each restated from the sources as the package's own need ([sources](../../sources/README.md)), drafted as designs with
their mocks, and agreed by the authors at gate 0; then the slices that build them, Struct\*'s viewer composing the
shared parts as they land.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `foundations` | the designs agreed | the scaffold, the sources, five drafts, their mocks, the slicing |
| `slice-1` | the layout | docking (one move operation, targets, the drag, Move to, locks, undo), the shell's file split, folds, homes |
| `slice-2` | the main area and the stage | `over` and the free rectangle, the toolbar line, placements, chrome slots, late registration, the keeper; Struct\*'s viewer moved onto the shared parts |
| `slice-3` | menus, selection, keys | context menus by kind, the selection grammar, the selection bar, find, the pick path, contexts, the ladder |
| `slice-4` | components | C1–C14 |

## The designs

| Design | Lanes |
|---|---|
| [docking](../../design/docking.md) | (slice-1) |
| [shell](../../design/shell.md) | (slice-1, slice-2) |
| [menus-and-selection](../../design/menus-and-selection.md) | (slice-3) |
| [keys](../../design/keys.md) | (slice-3) |
| [components](../../design/components.md) | (slice-4) |

## How this work runs

- Drafts in `drafts/`, agreed into `design/<topic>.md` at gate 0; written in the package's own terms, citing no project
  read as input (manifest, §own-terms).
- Gate 0 in two steps: **0a**, the authors read the scaffold, the sources and the drafts' text; **0b**, the mocks built
  from the agreed text (stories under `Design/Mocks/` in `packages/ui`'s Storybook, on its public parts) played. Code
  starts only after 0a's agreement, and the mocks are the only code before 0b.
- `@molstar/ui` is new in v6 and was never released: an API change is agreed in its design, never recorded as a break,
  and Struct\* and Seq\* move with it in the same lane (manifest, §unreleased-api).

## Done when

Every draft is agreed into `design/`, its mock played; the sources' needs each answered by a draft or marked app
layer; the slices' plans drafted with their lanes; the checks pass.

## Gate 0

Asked at 0a, each with a recommendation:

1. **The scaffold and the sources table**: as written? (Recommended: yes.)
2. **Docking**: own drag-to-dock on the shell's one model, its behaviours taken from dockview, FlexLayout, Lumino and
   Qt ADS, their code not adopted? (Recommended: yes; a library would bring its own model and frame.)
3. **The main area's default** (`docking`): `beside` until Struct\*'s viewer has played `over`, then decide?
   (Recommended: `beside` now.)
4. **Struct\*'s viewer**: move its generic shell code onto the shared parts (the keeper, overlays, lazy views, ordered
   contributions, the hover relay, `shellCommands`) in slice-2, keeping its look (beside, the corner pill)?
   (Recommended: yes; its look is its authors' call.)
5. **Gate in two steps** (0a text, 0b mocks), the mocks the only code before 0b? (Recommended: yes.)
6. **C14**: rewrite the package specs' app-specific examples generically? (Recommended: yes, rules unchanged.)
7. ~~The public API changes as breaks~~: settled 2026-12-05, none is a break (the authors: "the ui and struct is new
   to v6 .. so we are not breaking anything .. it waas never released"); the changes are listed in [state](state.md)
   for the designs' agreement only.

## Testing strategy

Every behaviour a story and a jsdom test driving its gesture with the browser's event order; the model's operations
headless (the layout, folds, placements, targets, `free`, `ListSelection`, `PickPath`, contexts); the drag with real
pointers in the browser at the look; the guards each draft names (`free.quick.ts`, `dock-drag.quick.ts`,
`list-selection.quick.ts`, `grouped-list.quick.ts`, `tree-focus.browser.ts`). Struct\*'s and Seq\*'s tests at every
merge.

## Stages and lanes

### Stage 0: designs

The scaffold, the sources, the five drafts (done for 0a); gate 0a; the mocks (`MOCKS-SHELL`, `MOCKS-DOCKING`,
`MOCKS-SELECTION`, `MOCKS-KEYS`), each a brief; gate 0b; the slicing (the slices' plans and briefs).

## Measurements

| What | Path and test | Budget | Stage |
|---|---|---|---|
| `@molstar/ui` shell bundle | `pnpm -C packages/ui size` | +12 kB (docking, folds, placements) | slice-1, slice-2 |
| a drag's frame | `dock-drag.quick.ts` | 0 B warm | slice-1 |
| a tree row's focus | `tree-focus.browser.ts` | a button's + 4 ms | slice-4 |

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, `packages/ui/package.json`, `scripts/workspace/inventory.json`, `.v6/changelogs/`, this
work folder.

## Known risks

- The shell's two files past the module bound: the split lane comes first in slice-1, before docking lands in them.
- Struct\*'s viewer's look tests (its layout sweep) see any shell change: run at every shell lane.

## Out of scope

Pop-out browser windows (docking, Tensions); Struct\*'s move onto `over` and the toolbar line (its authors' call);
Seq\*'s layout.

## Briefs to write

`MOCKS-SHELL`, `MOCKS-DOCKING`, `MOCKS-SELECTION`, `MOCKS-KEYS` after gate 0a; the slices' briefs after gate 0b.

Re-planned 2026-12-05: gate 0a agreed: questions 1–6 as recommended (the authors: "agree the rest as recommended"); 7 settled before it (no API change of `@molstar/ui`, Struct\* or Seq\* is a break: "the ui and struct is new to v6 .. so we are not breaking anything .. it waas never released", and of Seq\*: "that's also new. so there is no backwards compat to maintain for this").

Re-planned 2026-12-05: gate 0b agreed as recommended (the authors: "ok close this and write plan for next slice"); the drafts moved to `design/`; slice-1 planned in `execution/slice-1/`, each later slice planned at the close of the one before (the method's Finalize), so the slicing writes one plan, not four.
