# Plan: <work id>

<!-- The template for a work folder's plan, `execution/<work-id>/plan.md` (§plan-and-checklist): what and why, about a
     page or two, written once when the author agrees it. A re-plan adds a dated line at the end and never rewrites the
     plan. No status and no ticks here: the items and their ticks are in `checklist.md` beside it ([checklist.md](checklist.md)),
     where the current state is `state.md`'s. -->

The loop is [loop.md](loop.md); the items are [checklist.md](checklist.md). <!-- No status line: whether the plan is
agreed is the checklist's first gate, ticked with the author's words in its commit. -->

Work id `<work-id>`. <The milestone in one paragraph: what is built, from which designs, the author's words that set
it.>

## Where this is heading

<!-- One table: the earlier works (closed), this one, the next; so a reader sees the whole road. -->

| Work | Milestone | In one line |
|---|---|---|
| <work id> | <milestone> | <line> |

## The designs

<!-- Each agreed design this work builds and its lanes. The features check reads this table with the checklist's
     ticks: a design's row in the features table fails once every lane named here is ticked and the row still says
     planned. -->

| Design | Lanes |
|---|---|
| [<design>](../../design/<design>.md) | <LANE>, <LANE> |

## How this work runs

<!-- The loop's rules this plan leans on, and the fold-back it applies: one line each. -->

## Done when

<!-- What is true at the close, by feature, each checkable: a test, a view, a measurement. A package's examples compile
     against its root entry only. -->

## Gate 0

<!-- The decisions asked before stage 1, each a question with a recommendation. The answers, with the author's words,
     go into the designs or this plan's dated lines, never into the checklist. An app moved onto a shared part keeps its
     behaviour: the plan states it as it is now (measured), never picks the app's mode for it. Each design API an app
     could take (a menu by selection, a focus target, an overlay box) names the app that takes it in this work and its
     test, or "none this work" (slice-3: a selection's menu built in the package was never wired in the app). A need
     an application brought is shown beside its composition at the application (the public surface, views laid out and
     linked by the application): only what that composition cannot do is the package's to build, and a feature tying
     two views together says why they are not composed (a ring beside its region, built and cut). A new param or field
     is listed beside its node's existing ones, so a name clash is seen at Gate 0, not at the brief. -->

## Testing strategy

<!-- What every lane tests, what each stage adds (properties, conformance suites, drawing against the data), and each
     design's performance representatives with their paths. -->

## Stages and lanes

<!-- Each stage in a few lines: its lanes (brief, model, what), the gate that ends it, the fix point after it. A stage
     with a new visible part starts with its mock lane beside the draft; the gate plays the mock. The checklist has one
     line for each lane, gate, fix point, the novice pass, the measurements and Finalize. -->

### Stage 0: designs

<The drafts; the component patterns, then the view mocks composed from them; the code mocks (the API as types,
every draft's examples compiled); their reviews; the gate sheet and the gate where the author agrees them.>

### Stage <n>: <name>

<**<LANE>** (`briefs/<lane>.md`, <model>): what. The gate. The fix point after it, if any.>

### Last stage: use, measure, finalize

<Before a stage that moves mocks onto the built code, each mock's commands listed against the built API: one that runs
what is not built stays on its stand-in. The novice pass after the last lane that draws; the measurements at full size
against their budgets; Finalize (the
loop's).>

## Measurements

<!-- Budgets, not wishes: each bundle's expected growth a stage, as a number from its designs ("not grown" only where
     nothing is added); each time and allocation target with its path and its test, measured at the stage that builds
     the path. Each row names a runnable command; where none exists, writing it is an item of this plan, before the
     lane that grows the number. A lane adding code on a budgeted path has its size estimated in its brief and its raise
     asked at the gate before it, never after the code (slice-6). Before a bound is raised, the entry's largest contributors
     are read and what the entry does not need is named (a barrel import, a module loaded for one constant); the raise
     is asked only for what remains (slice-7: 36.8 kB of a raised entry was one barrel import). A bundle's budget is set from its design (the mock's parts) at the design gate, or
     re-set, measured, at the first drawing lane's merge; never carried from a guess made before the design (a +8 kB
     guess met +60 kB). A budget names what it counts (a call's arguments, a result the caller keeps), so the API the
     design agreed can meet it (slice-3: "0 B a row" for an extend whose ids array is its argument), and a raise names
     the figure it counts from, the work's start kept beside it (slice-4: two raises counted from a later figure than
     the table's). The gate is each bundle's target; a stage's expected delta is an estimate, reported when passed and
     asked before code when larger, never a stop while the target holds. -->

| What | Path and test | Budget | Stage |
|---|---|---|---|
| <bundle or frame> | <entry or scenario> | <+n kB, n ms, 0 B warm> | <n> |

## Order and parallelism

<!-- The tracks, what may run beside what, and what one lane owns at a time. -->

## Hot files (the orchestrator's only)

<!-- Files no lane stages: the lockfile, manifests, shared configs, the changelog folder, the work folder. -->

## Known risks

## Out of scope

## Briefs to write

<!-- The briefs the orchestrator writes before each lane starts. -->

<!-- Re-plans, one dated line each, appended here: "Re-planned <date>: <what changed> (the author: "<words>")." -->
