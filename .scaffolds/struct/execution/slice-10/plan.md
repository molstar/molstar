# Plan: slice-10

The loop is [the method's](../../../_method/loop.md), at most three lanes at once, one heavy command at a time; the items are
[checklist.md](checklist.md).

Work id `slice-10`. The viewer in use: a click on a thing gives what can be done with it, what looks like a control is
one, an optional thing is one press, and a menu fits what is under the pointer. The author (2026-12-24): "when selecting
a "component" node, the inspect panel is empty. i think it should have the "common actions""; "i would expect the color
swatch in the tree to be interactive, but it isn't"; "why can't i edit that particular node in the tree and have to go
to the parent. this should be doable"; "can we reconcile these patterns into something more usable?"; "i wonder if we
can get rid of the "State tree" tab and instead make this a toggle in the "Scene" tab"; "maybe it should also contain the
"swithc to selection mode""; "these are just example and we should implement these as general patterns where
appropriate which we later specialize."

Six audits are kept whole in [audit/](audit/): [the scene](audit/scene.md) (a table of every kind of row), [work that takes
time](audit/async.md), [menus, modes and focus](audit/interact.md), [the app in use](audit/walk.md), [embedding](audit/embed.md) (slice-12's),
[the lens](audit/lens.md) (Seq\*'s). An id like SCENE-2 is theirs. Part of [the polish](../../../workspace/plans/struct-polish.md).

## Done when

- No row of the tree gives an empty inspector; a test walks every kind and finds its actions in both the menu and the inspector.
- Density, unit cell, membrane and symmetry go from off to shown by one press on the row, waiting shown on it.
- No control of the viewer or its extensions is silent after a press: the audit's table of async starts
  ([async.md](audit/async.md), 1.1) walked again, each row answered at once.
- A density channel's level and color are changed at its own row, by its swatch and its inspector.
- Nothing in the audits marked a failure is left without a commit or a line in the TODO.
- A novice does the five tasks of the last stage without a dead end.

## The rules this work adds

Each is one pattern, applied to every place that has the need; all but 6 go into `design/ux-principles.md` at Gate 0.

1. **One list of actions a row** feeds its "…", its right-click and its inspector's bar; an extension's rows join it.
2. **A mark that looks like a control is one**; else it does not look like one.
3. **A thing is edited where it is**; what it shares with its siblings is one line that leads there.
4. **An optional thing is a switch**: one press loads, fetches, computes and shows. A click on its row only picks it.
5. **What a focus moved, its end returns**, unless a hand moved it since; what the person opened stays.
6. **A menu is about what is under the pointer, and knows the mode**; a row that can never apply is not there, one a step away
   from applying is greyed with its reason.
7. **Every press is answered at once**, where it was made, however long its work takes (ui's `design/activity.md`).

## The designs

| Design | Lanes |
|---|---|
| [drafts/scene-rows.md](drafts/scene-rows.md) → `design/scene-model.md`, `design/views.md` | ACTIONS, MARKS, SWITCHES, STATE-TREE |
| [drafts/menus-and-modes.md](drafts/menus-and-modes.md) → `design/interaction.md` | MENUS, FOCUS |
| ui's `design/activity.md` (its slice-12) | SWITCHES, WAITING |

## Stages and lanes

### Stage 1: what is wrong today (no design needed)

- **FIXES-SCENE** (normal, a closed list): SCENE-2, 3, 8, 10, 11, 15.
- **FIXES-FOCUS** (normal, a closed list): INTERACT-7, 12; WALK-3, 20.
- Gate 0 may run beside it.

### Stage 2: the rows

- **WORDS** (small, a table agreed at Gate 0): one name an action, INTERACT-18 and WALK's I. First: the next lanes write the labels.
- **ACTIONS** (core): the viewer's table of row actions; the header's "…", the inspector's bar (ui's `ActionBar`); measurement's value and atoms;
  groups and sections picked. Its action ids are slice-12's part ids from the start.
- **MARKS** (normal, after ui's ROW-PARTS): `ColorButton` on every color in the tree; a channel's own inspector; Density's inspector without its doubles.
- **SWITCHES** (normal, after ui's ACTIVITY and EDITS): every control that sets a value edits a key; a stub declares its eye and its cost; one off state; the owned node not a second row.
- **WAITING** (normal, after ui's ACTIVITY and CONTENT): density, export, Apply, Snapshots; the 12 loaders; a Cancel only where it stops.
- **STATE-TREE** (normal): the toggle in Scene's toolbar; the tab retired, its ids led to the mode.
- Gate 1: 1TQN, 9ZZZ and 4V6X, every row clicked.

### Stage 3: the pointer

- **MENUS** (normal): the menus by kind, mode and selection; a menu for the band, volumes and shapes; the mode told and switched.
- **FOCUS** (normal): its camera move by the camera feature (INTERACT-2: `move()` is private there); an empty click and a second click end it; the residue marked in the band; Restore. With Seq\*'s BACK.
- **SEQ-TRACKS** (normal, after Seq\*'s VALUES and LENS-BAND): Struct\* and its extensions use what Seq\* gained. The author (2026-12-24): "we should have
  struct* use all of these features effectively (including in the extentions that add plddt etc)".
  - `SequenceTrackProvider` gets an optional `cell`, Seq\*'s `TrackCell`: a track composed is a track that says its value, with no wiring in the viewer.
  - One function a quantity: the cell, the hover card and the 3D label never say it in two ways.
  - Today one extension adds a track. The others with a value a residue, each decided in the lane:

    | Extension | Data | Recommended |
    |---|---|---|
    | model-archive | pLDDT | has its track; its cell: score and band |
    | pdbe | the quality report's issues | a track; cell: the issues' names |
    | rcsb | geometry issues, density fit, random coil index | a track each, added by the person; cell: value or issue |
    | sb-ncbr | partial charges | a track, a residue's sum; cell: the charge |
    | dnatco | the NtC class of a step | a track for nucleic chains; cell: the class |
    | anvil | residues in the membrane | a track of ranges while the membrane is shown |
    | assembly-symmetry, wwpdb | not a value a residue | none |

  - Whether a track is on by itself follows its data's cost: `auto` only when the data is already in the file.
- **LOOKS** (normal): the inspectors of Density, Focus and a representation; the empty start; WALK-22 to 25, 31 to 38.
- The novice pass (once; tasks: load an entry, color one chain, show the density of the ligand, measure and remove, find the way
  back after a focus), one fix lane, the measurements, the last gate, Finalize.

## Research

None.

## Measurements

| What | Command | Budget | Stage |
|---|---|---|---|
| the viewer's size | `node packages/struct/_measure/sizes.mjs` | within its bounds; raised with the cause when a stage needs it | 2, 3 |
| opening the tree's menu on 4V6X | the viewer's scene tests, heavy lane | no slower than the hand-kept list, its base taken by ACTIONS | 2 |

## Gate 0

The real choices; each draft says the recommendation already.

1. **At most four actions as buttons in an inspector, Remove never among them?** Recommended: yes.
2. **A second click on a picked row keeps it** (today it unpicks, a written rule: half of "i have to click it twice"). Recommended: yes; Escape unpicks.
3. **One press on an eye may download code, call a server and compute?** Recommended: yes; the row names the server
   first, off hides and keeps the look.
4. **The State tree a toggle in Scene, off at each start** (it was made a tab on 2026-11-30)? The two are then never side by side. Recommended: yes.
5. **A click on nothing ends the focus, as well as resetting the camera**; a click on what is focused ends it too. Recommended: yes, with a
   "Restore" in the status line.
6. **The end of a focus returns the sequence and the camera** (decided, the author, 2026-12-25), each unless a person moved it since.
7. **A color mark on structure representations too?** Recommended: later: a scene node carries no color, so each row would need a read of
   its own; the other kinds first, then measured (changed by the review).
8. **A plain click in the band always selects, whatever the mode?** Recommended: yes, as now, and the mode's hint says so.
9. **The words**: "Load" for what enters the scene, "Export" for what leaves; the rest of the table in the draft. Recommended: as there.

## Risks, and out of scope

- ACTIONS touches every kind's menu: its test over all kinds is written first, on today's menus.
- Several rows picked at once (SCENE-13): after ACTIONS, a plan of its own. The tree following the canvas's hover (INTERACT-17): the same.
- The false surfaces on WebGPU (WALK-1) are `@molstar/graphics`', not this work's; they come before a release.
