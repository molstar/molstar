# Plan: <work id>

<!-- The template for `execution/<work-id>/plan.md` (§plan-and-checklist): what and why, a page or two, written once when
     the maintainer agrees it. A re-plan adds a dated line at the end. No status and no ticks: those are in
     `checklist.md` and `state.md`. Written also where the work starts on the maintainer's word alone. -->

<What is built and why, in a paragraph, with the maintainer's words that set it. The work before this one and the one
after, in a line each.>

## Done when

<!-- What is true at the close, each checkable: a use, a test, a measurement. -->

## The designs

<!-- Each design this work builds and its lanes; `features-planned.ts` reads this table with the checklist's ticks. A
     need an application brought is composed at the application first: only what that cannot do is a library's. -->

| Design | Lanes |
|---|---|
| [<design>](../../design/<design>.md) | <LANE>, <LANE> |

## Stages and lanes

<!-- The size of each lane (loop, Size decides the process), the core ones first, and what may run beside what. A stage
     ends in something the maintainer can use, with one thing to try for each feature, and its gate comes after all it
     judges: early use finds what a late gate finds dear. What draws or demonstrates starts with its mock or storyboard.
     The last stage: the novice pass, its number of runs and tasks (loop, Findings), one fix lane, the measurements, the
     gate, Finalize. -->

### Stage <n>: <name>

- **<LANE>** (<normal | core>): <what>.
- Small: <items>.
- Gate: <what is used, what is decided>.

## Research

<!-- The questions worth a page, each with what its answer would change and the gate it goes to (loop, Research); none is
     a dependency of a lane. "None" is an answer. -->

## Measurements

<!-- Budgets, not wishes (§performance-tested), each with a command that exists, measured where a stage can move it, not
     only at the close. A budget is set from the design, says what it counts and names the figure it starts from. What a
     size grows by is trimmed first, never met by loading late what the first use needs. -->

| What | Command | Budget | Stage |
|---|---|---|---|
| <a path> | <the command> | <n, from n today> | <n> |

## Gate 0

<!-- The decisions asked before the first lane, each with a recommendation, the draft already saying it. -->

## Risks, and out of scope

<!-- Re-plans, a dated line each: "Re-planned <date>: <what changed> (the maintainer: "<words>")." -->
