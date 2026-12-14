# State: slice-1   (updated 2026-12-14, by the orchestrator)

Branch: `claude/upstream-shared-needs-d6b932`   Head: `80a1d5b69` and the state's commits

## Where it stands

Stage 1 built, reviewed and merged on the integration branch.

## In progress

Nothing. READERS is merged (`2ac6ad8ec`), its changelog and breaking entries written.

## Owners

None yet.

## Next

1. Gate 1, with the sibling works: the whole quick lane, the checks.

## Blockers and open questions

None. Checked against real portal files (dataset 10102, never staged): 22,869 instance points of 72 instances, 4 oriented
points and 19 points read, no line left out. Followups: the plugin shows no reader's
warnings; the DCD and DSN6 readers pass an `Error` as a message; a malformed NDJSON line throws.

## Verify

`pnpm test:unit packages/io`; the instance's checks (`../../AGENTS.md`, Checks).
