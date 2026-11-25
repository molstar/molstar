# Fold-back: what foundations taught (draft, for the author)

The first work of Struct\*'s scaffold: 24 drafts from a read-only inventory, one review round (A1–A5), 15 view mocks
and two extension mocks over `@molstar/ui`, the component patterns with a measured checklist and an alignment sweep, the
`@molstar/ui` round the mocks asked for, Gate 0 answered as recommended, the drafts amended and checked against
compiled code mocks, promoted into `design/`, and a slicing plan batched by layer.

Each proposed change is one item the author decides: "Proposed: … Why: … Where: …". Where to:

| Code | Where |
|---|---|
| **P** | principles (the instance's adaptations, or the package's home) |
| **D** | a design |
| **S** | a package `_spec` |
| **C** | a check |
| **L** | the next loop file (and `_method/`) |

## A. What each gate, lane and use found, by kind

| Gate, lane or use | Bug | Missing design | Look | Other |
|---|---|---|---|---|
| review 1 (four cold reviewers) | 24 code claims | ~125 consistency, UX, principles | — | A1–A5 for the author |
| mock lanes and their review | — | place contracts, `@molstar/ui` rows | ~30 (by measurement) | — |
| the author's use of the mocks | 2 | particles, `runTask`, label formats | ~20 | each a rule or a check |
| Gate 0 sheet | — | 35 gaps, 12 drift | — | 17 answered by the mock reviews |
| code mocks (`tsc`) | ~40 disagreements | 13 names | — | — |
| promotion (the scaffold's checks) | — | 10 Defaults | — | ~400 mechanical flags |

The author's use found the looks the lanes did not, until the patterns and the sweep made them measurable; the type
check found what four reviewers and the gate did not.

## B. What this work taught

1. **Patterns before view mocks, proven by measurement.** (P, L)
   - Proposed: a scaffold that mocks views first builds the shared component patterns, each page proving its rules by
     a measured checklist and a sweep; a view mock composes them and is reviewed against them, never by eye alone.
   - Why: the author kept finding spacing and alignment errors in mocks composed lane by lane; after the patterns, the
     checklist and the sweep, the remaining remarks were about behaviour, not pixels (`424e432bb`, `c2bf076f3`).
   - Where: the principles' ui module (mocks), the instance's adaptations.
2. **Code mocks compile before a design gate.** (P, L)
   - Proposed: the public API as types and every design's code examples compiled against them, before the gate that
     agrees the designs.
   - Why: about forty disagreements between drafts, and with the real `@molstar/core` and `@molstar/ui` types, that
     four reviews and the gate sheet missed (`fc304f8a2`).
   - Where: `_method/plan.md` (stage 0), the instance's adaptations.
3. **A remark on a mock becomes a rule, and a check where it can be measured.** (D, C)
   - Proposed: every correction the author makes on a mock is written into the visual language (or the UX
     principles) in the same change, and into the sweep or the checklist when it is measurable.
   - Why: the toolbar's gap, hover-only actions, docking on the right and duplicate header words each recurred until
     written down; the gap is now a sweep check (`c2bf076f3`, `d7e0890ac`).
   - Where: `design/visual-language.md`, the sweep, the patterns' checklist.
4. **One gate sheet, answered in a line.** (L)
   - Proposed: a design gate is a sheet of every open question with its recommendation, the ones already answered
     marked, so the author answers "as recommended, except …".
   - Why: 115 items answered in one line (`7f2f01782`, `9a5c19d48`).
   - Where: `_method/loop.md` (gates).
5. **The orchestrator commits by path; lanes never stage.** (L)
   - Proposed: on a shared checkout a lane neither stages nor commits; the orchestrator commits the paths a lane
     reports, never `git add` of a whole tree.
   - Why: one lane's rows landed in another change's commit (`7654f9ab2`), and a staged copy could differ from the tree.
   - Where: `_method/loop.md`, `_method/brief.md`.
6. **Promotion is a mechanical step with its own check list.** (L, C)
   - Proposed: promotion copies the drafts, rewrites their links (never example links), turns numbered spec
     citations into words, adds Defaults where the check asks, fills `pending`, and runs every check before the
     gate's commit.
   - Why: about four hundred flags at promotion, all mechanical (`7c0bd5ca2`).
   - Where: `_method/loop.md` (finalize a design work).
7. **Configurable when in doubt.** (P, D)
   - Proposed: where a decision picks one of several reasonable options, the pick is the default of a configuration
     item; shape decisions stay one way.
   - Why: the author at Gate 0: "when in doubt, generally go with "configurable" route."
   - Where: the instance's adaptations (it shapes every design's Configuration table).

## C. The earlier fold-backs' rules, checked against this work

Struct\*'s first work: no earlier fold-back of its own. The method's rules from Seq\*'s fold-backs held where they
applied: designs first with a mock for what is drawn (every view), measurements as budgets (the slicing plan), a mock
a reference and not the truth (the mock rules), the work folder kept (this folder).

## D. Not proposed

- The order of the slices and their lanes: the slicing plan's, decided there.
- The names the code mocks invented: reviewed at slice-0's gate (the slicing plan).
- The extensions not yet mocked: built from the pattern in slice-3.

## Self-check (§self-check), on the claim "these proposals make the loop truer to what was built"

1. **Assume it holds.** B1–B3 move the look's errors and the API's from the author's eye to measurements and the
   compiler; B4–B6 cut the orchestrator's mechanical work; B7 records how the author decides.
2. **What it rests on, negated.** That the patterns and the type check catch most of what matters.
3. **The negated world.** The patterns pass and a view still feels wrong (an interaction, a flow): the author's use
   finds it, as it found particles and `runTask`, which no measurement would.
4. **Both held.** Measurements and the compiler for the mechanical; the author's play stays at every gate for the
   rest. Carried as a standing tension: the author's use is the only source of missing designs.

## Questions for the author left by this close

- Which of B1–B7 to merge, and where.

## Decided by the author

Decided by the author, 2026-11-25: merged: "Merge all"

Applied: B1, B3, B5 and B7 as lines of the instance's Adaptations (`principles/README.md`); B2, B4 and B6 as "A design
gate" in `_method/loop.md`'s Gates, with the plan template's stage 0; B5 also in `_method/loop.md`'s Lanes at once; B3
in `design/visual-language.md`'s Decision.
