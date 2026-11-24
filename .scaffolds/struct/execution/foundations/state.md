# State: foundations   (updated 2026-11-24, by the orchestrator)

Branch: `struct-viewer`

## Where it stands

The scaffold is started and its checks pass. Stage 1 has 22 drafts in `drafts/` (index and the questions by weight in
`drafts/README.md`): 285 feature rows, 238 edge cases, every cited id resolving. The author's decisions so far, in
`sources/author`: wrap the Mol\* plugin engine whole; parametrize everything; the engine (and graphics) off rxjs onto
`@molstar/core/reactive`; events beside states (both forms where a current value exists); a plural view API with one
view in v6, a scene per view in 7.0. Nothing is committed yet.

## In progress

None.

## Next

1. The author reviews the drafts as a whole and answers `drafts/README.md`'s questions.
2. The drafts revised and promoted into `design/`; then stage 2, the storybook package and the mocks.

## Blockers and open questions

- Gate 0's questions are in the plan.

## Verify

The scaffold's checks ([../../AGENTS.md](../../AGENTS.md), Checks), after `git add .scaffolds`.
