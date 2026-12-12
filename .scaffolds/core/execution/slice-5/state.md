# State: slice-5   (updated 2026-12-12, by the orchestrator)

Branch: `claude/upstream-needs-179c8b`   Head: the scaffold's commit

## Where it stands

GATE 0 as recommended (questions 1 and 4 by the author's words); SPHERE, BYTES, INPUT merged (`076ed3bd5`) but I1.
Left: the review, GATE 1 (the wheel and pinch by hand), I1's decision, the close.

## In progress

Nothing.

## Owners

None yet.

## Next

1. GATE 0: the authors answer the plan's questions 1–5 and agree the draft.
2. `loop.md` filled; the checks' scope widened; SPHERE, BYTES and INPUT started, each on its own branch.

## Blockers and open questions

- **I1, for the author**: the wheel's modifiers from the event would make a trackpad pinch (a Ctrl wheel) match no
  binding: the trackball's `scrollZoom` binds none and `Binding.match` is exact, so pinch zoom stops in Chrome and
  Firefox. The change is one line in `onMouseWheel`; it lands with a graphics change (`scrollZoom` also on Ctrl), or
  not at all. Recommended: both together, in the graphics scaffold's `slice-4` ZOOM lane's area.
- `mvs/runtime/src/_test/registry.test.ts` failed once in the whole quick lane, passes alone: checked at the gate.

## Verify

The instance's checks (`../../AGENTS.md`, Checks), green on 2026-12-12.
