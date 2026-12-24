# Loop: independent-ui

Runs by the method's [loop](../../../_method/loop.md). This work's values and changes:

- **No gates.** The maintainer gave the decisions to the orchestrator, by the plan's principle; asked only where a user of
  an app would see a big change that the plan's "Seen" does not name. A stage ends with a short report, and work goes on.
  Core designs are written and reviewed, not agreed first.
- **The novice pass**: 1 time. **Agents that run tests**: at most 2, all through the one lock; agents that only read may
  run beside them.
- **The tool for a look**: headless Chrome by script.
- **The hot files**, the orchestrator's alone: `pnpm-lock.yaml`, `.changelogs/unreleased/independent-ui.md`, this folder's
  `state.md`, `checklist.md` and `findings.md`. A lane reports what it needs there.
- **Not owned**: `packages/graphics`. A need of it is a row in `findings.md`.
- **Checks**: this folder is `workspace`'s, which has no `check.json`; a lane runs `ui`, `core`, `seq` or `struct` by the
  package it changes, and a merge runs all those touched.
