# Struct\* polish: the index

Status: planned (2026-12-24), before the Gate 0s.

The author's request of 2026-12-24: a polish of the Struct\* viewer, "implement these as general patterns where appropriate which we later
specialize". Seven audits; six work folders, each design reviewed once against the code (their `reviews/`), each with its own plan, checklist and questions. This page has only what is between them.

## The work

| Work | What | Plan |
|---|---|---|
| ui `slice-12` | every press answered at once, work that takes time, a row's and an inspector's parts, the page's scale bar | `ui/execution/slice-12/plan.md` |
| struct `slice-10` | the viewer in use: the tree, the inspector, switches, menus, focus, State tree a toggle | `struct/execution/slice-10/plan.md` |
| struct `slice-11` | the first load | `struct/execution/slice-11/plan.md` |
| struct `slice-12` | embedding, whole or in part | `struct/execution/slice-12/plan.md` |
| seq `tenth-slice` | the way back to the whole sequence; the lens | `seq/execution/tenth-slice/plan.md` |
| workspace `agent-guides` | guides in the published packages, so that agents build good apps on Mol\* by default | `workspace/execution/agent-guides/plan.md` |

## The order

At most three lanes at once.

1. **What is wrong today**: struct `slice-10`'s FIXES-SCENE and FIXES-FOCUS, `slice-11`'s LOAD-BENCH. No gate before them.
2. **The ground**: ui's RUNS, ACTIVITY, EDITS and CONTENT; seq's BACK; `slice-11`'s BOOT, MVS-HEADLESS and SHELL-FIRST.
3. **The viewer**: `slice-10`'s ACTIONS first, then the other rows, then the pointer; the lens's mock beside it.
4. **The middle of embedding**: `slice-12`'s PARTS and MOUNT; `slice-11`'s second stage; the lens, if its mock convinces.

| This | waits for |
|---|---|
| `slice-10` SWITCHES, WAITING | ui ACTIVITY, EDITS, CONTENT |
| `slice-10` ACTIONS' bar, MARKS | ui ROW-PARTS |
| `slice-10` FOCUS | seq BACK |
| `slice-10` SEQ-TRACKS | seq VALUES, LENS-BAND |
| `slice-12` PARTS | `slice-10` ACTIONS (its action ids are the part ids) |
| `slice-12` CANVAS, MOUNT | `slice-11` SHELL-FIRST (both change how a viewer and its canvas are made) |
| `agent-guides` stage 3 | its designs, reviewed (Gate 1); `slice-12` DOCS |
| `agent-guides` GUIDES | `slice-12` PARTS, MOUNT |
| `slice-11` LATE | ui ACTIVITY (the wait shown) |

## Before the first publish

Not this branch's: it ends at its merge. Nothing goes to npm yet, and the first stable v6 has a branch of its own later (the author, 2026-12-24).
What that branch needs from here:

What breaks a host, so it lands before the packages are first published: `createStructViewer` before its canvas (`slice-11`); typed overrides,
ids with an owner, `./*` closed (`slice-12` SPEC, PARTS); the settings removed from Seq\* (`tenth-slice`). And one fix that is
`@molstar/graphics`': the false triangles of molecular surfaces on WebGPU (WALK-1), which has work of its own.

The first stable release also waits for `agent-guides`; a `dev` one does not.

## The decisions that shape it

The rest of each Gate 0 is taken as recommended unless the author says otherwise.

1. One press on an eye may download code, call a server and compute (`slice-10`, 3).
2. A second click on a picked row keeps it; Escape unpicks (`slice-10`, 2).
3. A click on nothing ends the focus, with a Restore; the sequence returns, the camera stays (`slice-10`, 5 and 6; `tenth-slice`, 1).
4. State tree a toggle in Scene, off at each start, never beside the scene (`slice-10`, 4).
5. The viewer resolves before its canvas, and says so when there are no graphics (`slice-11`, 1).
6. A part is a section, an action or a piece of the frame, its id API for 6.x (`slice-12`, 2).
7. The scale bar: the page's on screen, the canvas's in an exported image (ui `slice-12`, 4).
