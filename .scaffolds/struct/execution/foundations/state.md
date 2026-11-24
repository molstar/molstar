# State: foundations   (updated 2026-11-24, by the orchestrator)

Branch: `struct-viewer`

## Where it stands

Stage 1's 22 drafts are revised after review 1 (`reviews/README.md`; the author took A1 to A5 as recommended): the
engine's state tree is the data's truth, the rxjs move waits for the replaced viewer's deletion, engine capabilities
stated as they are, docked panels with a stage pane, a selection history. 299 feature rows, 260 edge cases, every
cited id and command id resolving; the scaffold's checks pass.

## In progress

None.

## Next

1. The author reviews the revised drafts (`drafts/README.md`: decided A1–A5, the remaining questions), including the
   new defaults phase 2 introduced (click slop, histories, toast time, export card width, DPI, debounces, limits).
2. The drafts promoted into `design/`; then stage 2 (the storybook package, the mocks) and slice 0's spike.

## Blockers and open questions

- Gate 0's questions are in the plan.

## Verify

The scaffold's checks ([../../AGENTS.md](../../AGENTS.md), Checks), after `git add .scaffolds`.
