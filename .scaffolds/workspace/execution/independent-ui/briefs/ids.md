# Lane IDS: a 64-bit id is never rounded

**Size**: core. **Base**: the head the orchestrator gives, on `upstream/ids`, in a worktree of its own.

**Goal**: an integer id past 2^53 (`720575940623626001`) read from text, an address, JSON or a column stays that id in every
place Seq\* compares, orders, prints, looks up or stores it. v6's first release waits on this: it changes what a long number
in a document means.

**Read first**: `reports/core.md` from "64-bit ids" to Step 5, whole: it is the design; its questions are answered as it
recommends. `packages/core/src/repr/**/_spec`, Seq\*'s specs on records and themes. The report was read, not run: each
claim is confirmed by a red test before it is acted on; one that is wrong is said so and dropped.

**Items**, in order; 2 and 3 in one commit, 4's two halves in one commit:

1. **`integerId`** and the text reader, printer and schema table of Step 2, with Step 3's guards in Seq\*. Proof: Step 2's and
   Step 3's tests; one spec with a long id in every open door draws, finds the right one of two neighbours, shows each digit.
2. **JSON**, Step 4. Proof: its tests, and the cost measured on 300,000 numbers with and without a long one.
3. **`uint64`**, Step 5, with Seq\*'s guards in the same commit. Proof: the conformance language over every codec.
4. **Specs** of repr and Seq\* say the rules (an id is a name; one form; what each schema type does), present tense.

**Files**: yours `packages/core/src/repr`, `packages/core/src/data/cbor`, `packages/seq/**`, `packages/struct/plugin/src/session`
(the comment and the drop only). Not yours: `packages/ui`, `packages/graphics`, the hot files of `loop.md`.
**Checks**: the touched test files, then `check edit` for core and for seq; the merge check is the orchestrator's.
**Rules**: the loop, Always; root `AGENTS.md`. No history in specs.
**Report**, under 400 words: commits, items with proof, report claims found wrong, every expectation changed with why, pinned
hashes unchanged or not, the changelog text, questions with a recommendation.
