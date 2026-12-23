# Findings: <work id>

<!-- The template for `execution/<work-id>/findings.md`: what was found, by whom, and where it went. One file, so nothing
     found is in two lists. Delete the comments once filled. -->

## Lanes and gates

<!-- A row at each merge and gate, never rewritten. Items answers each numbered item of the brief: `1 ✓ <proof>; 2 ✗ not
     landed: <where it went>` (`features-planned.ts --brief <brief.md> --findings <this file>` fails one left out). -->

| Lane or gate | Merged | Items | Failures | Polish | Left |
|---|---|---|---|---|---|
| <LANE> | <date> (`<commit>`) | 1 ✓ <proof> | <n: what, by the review, the look or the use> | <n> | <what, where it went> |

## Open items

<!-- The maintainer's words the same turn, quoted; the novice pass's; a review's leftovers; a flaky test, its file and
     seed. Failures first: they are fixed. Polish waits for the gate. An item leaves when it is fixed (its commit in the
     row above), or at the close, to the TODO or the next plan. -->

- **<failure | polish>**: <what is seen, where; who, "<their words>">. Done when: <the test or the use>.

## Questions for the next gate

<!-- A choice, or a place where code, spec and design disagree (§drift-notes): what each says, the options, the
     recommendation. Answered, it goes into the design and leaves this list. -->

1. <question>. Recommended: <answer>, since <why>. Goes to: <the design, the lane>.
