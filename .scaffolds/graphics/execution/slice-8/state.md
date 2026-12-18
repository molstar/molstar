# State: slice-8   (updated 2026-12-18, by the orchestrator)

## Where it stands

The plan written; ORCH's items under way, CULLER's in its lane.

## In progress

ORCH: U92, U112, U114, U105, U21. CULLER: U95, U94.

## Next

Merge CULLER; the checks; tick the checklist with the commits.

## Blockers and open questions

None.

## Followups

- **U94, moved out**: a paged object not culled on the GPU for a frame's view draws nothing (`merged.ts`'s `cull`
  sets mode `'none'`, no CPU fallback): any frame where its `dispatch` returns false (no segments, kernels not ready)
  or is not called for that view draws none of it. Leads, unchecked: a ramped opacity gives targets another store
  object key, a new store object; the share's shape changes and the other parts' records are refreshed (`viewLost`);
  making an object relays every object's layers (`applyLayers`), possibly new defines and pipelines for all; the
  scene's commit clears the Hi-Z and is time-sliced, its frame hold bounded (`MaxCommitHoldMs`), where a seek may hold
  until prepared. Next: a Dawn case on a whole canvas, two targets of a paged representation, one's alpha ramped over
  frames, the drawn instances counted per frame around the commit.
