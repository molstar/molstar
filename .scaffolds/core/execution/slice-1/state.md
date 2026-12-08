# State: slice-1   (updated 2026-12-08, by the orchestrator)

Branch: `claude/core-repr-needs-323828` (from `master` at `edf9a5668`)

## Where it stands

Gate 0 agreed 2026-12-08, questions 1–13 as recommended (the authors: "agree the rest as recommended"). The six
designs are in `design/` (definitions Provisional, for slice-2), their `## In the specs` rows naming the sections of
`repr`'s spec each lane writes into (the sections exist, so the check passes before the content lands). Nothing implemented; no code changed.

## In progress

- Nothing runs.

## Next

1. The authors' word on the four refinements the review's fixes make to agreed decisions (Blockers).
2. When a language on the tree starts building on it: the integration branch `core/scaffold` from `master`, this
   branch merged into it; the ATOMS brief from the plan's stage 1 (it adds `packages/core/AGENTS.md`, Q12, and its
   pointer to `no-design-citations.json`).

## Blockers and open questions

- Four refinements to agreed decisions, from the designs' review (findings.md): a seventh change class `relink` (a
  referrer whose ref a move rewrote; Q10 said six); remarks on any node, the `remark` op reaching a slot's node or a
  data form by a `path`; `;` comments read as remarks by the stored S-expression codec only (the people's reader skips
  them, so composers' texts keep their revisions); `set-rows` budgeted with the whole column's hash and compare that
  every apply pays (the chunked column hash decided on ROWS's measurement).

## Verify

The instance's checks in `../../AGENTS.md` (Checks); all green on 2026-12-08 at Gate 0's commit.
