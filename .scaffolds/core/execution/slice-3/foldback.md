# Fold-back: what slice-3 taught (draft, for the authors)

Slice-3 built what a language on `repr` needs, in lanes and four gates:
- **Stage 1**: HEADS (dotted namespaces, operator kinds of data forms; R12, R13) beside RECORDS (record kinds; R14);
  GATE 1 and its fix lane.
- **Stage 2**: PLACES (insert, remove and move by index among id-less siblings; diff, classes and merge over them;
  R15, and R18: no empty list left by a patch); GATE 2 and its fix lane.
- **Stage 3**: ALIGN (CBOR columns padded by nested self-describe tags, every column a view; R17) beside THROUGHPUT
  (the S-expression reader at its rate, a differential fixture; R16); GATE 3 and its fix lane.
- **The last stage**: the measurements, PERF (a regression they found), SPECREAD and its lane, VALIDATORS (R19, placed
  late: a range reader's validators), the last gate.

Each lane ran on the strong model, got a fresh strong review and a fix round, and merged with the whole workspace's
checks. Nothing here is applied before the authors' line at the end. Each proposed change is one item: "Proposed: …
Why: … Where: …", coded as slice-2's (P principles, D design, S spec, C check, L loop).

## A. What each gate, lane and read found, by kind

From `findings.md`.

| Gate, lane or read | Bug | Missing design | Other |
|---|---|---|---|
| Lane reviews (HEADS, RECORDS, PLACES, ALIGN, THROUGHPUT, VALIDATORS) | PLACES 1 must-fix (an operator node with an id inserted by index) and 5 should-fix, one already on master (`diff`'s remark op refused by apply); ALIGN 0 bugs, a float view scanned twice; THROUGHPUT 0 differences in a 790k-input differential; VALIDATORS 1 must-fix (a replaced file's date when its bytes are held) | 0 | the authors' calls: six (RECORDS), two amendments (PLACES), the padding mechanism (ALIGN's design) |
| GATE 1's, 2's and 3's fresh reads | 1 code gap each (GATE 2: an id-less node moved to a non-index place; GATE 3: a category's codes never a view) | 0 | untrue spec lines, stale design lines in each |
| The gates' fix lanes, reviewed | GATE 3's: a fractional category code accepted (the parent refused it) | 0 | wording nits |
| The two stage-3 lanes meeting | 1: THROUGHPUT's fixture built from the conformance suite ALIGN extended | 0 | the fixture made append-only (GATE 3) |
| The measurements | 1 regression (CBOR, a tree with columns at every node, +4 %) | 0 | two accepted calls (float decode alone; record `expand` within noise) |
| SPECREAD | 1 untrue statement | 0 | Tests and Configuration incomplete; diff's laws cited, not stated; four duplicates |

Read:
- **The gate reads still find code gaps the reviews passed**, one a gate (slice-2: 3, 10, 2); fewer, after slice-2's
  B1 (the review reads the design's rules one by one).
- **The measurements at the end found what no lane measured**: ALIGN's and the reviews' rows were large columns; the
  cost was per column, on many small ones (a weak-set mark each). PERF made that tree 39 % faster than the parent.
- **The runner moves rates**: the reader met its goals bundled and missed one under the test runner, whose module
  runner reaches an imported name through its namespace each use.
- **A gate's checks and a gate's reader shared the tree**: the checks' `git add` staged a reader's scratch test, and
  the next scaffold commit took it (32755b39a; removed 074d5c127).

## B. What this slice taught

1. **The checks stage nothing a reader may have written.** (C, L)
   - Proposed: the merge gate's checks that read the index run on a temporary index of the tracked paths (`GIT_INDEX_FILE`),
     never `git add` in the working tree; until then, no reader runs while the checks do, and readers write scratch
     files outside the repository.
   - Why: a reader's scratch test was committed by the next scaffold commit (A).
   - Where: the loop's Gates; `_method/_checks/` (offered to the method).
2. **A cost per item is measured on many small items, not only on a few large ones.** (L)
   - Proposed: a lane that adds work per column, per node or per value in a codec or a walk measures a tree of many
     small items beside its large-item rows, against the parent, before its review.
   - Why: CBOR's per-column mark cost 4 % on a tree of 2×10^5 small columns, unseen by every large-column row (A).
   - Where: the brief template's measurements; the review prompt.
3. **A rate is measured under the harness that guards it.** (D, L)
   - Proposed: a rate goal names its runner (the heavy lane's) and its reference machine; a lane's speed-ups are
     measured there, bundled numbers beside them only as context.
   - Why: the reader's goals met bundled were missed under the test runner until the loop's imports were bound locally.
   - Where: the design template's measurements; reader-throughput T1 (done).
4. **A recorded oracle names its inputs.** (L)
   - Proposed: a fixture built from another suite takes its texts by name and compares by text, never by position, and
     its update refuses to change a record without an explicit flag.
   - Why: a tree added to the conformance suite moved 40 records of THROUGHPUT's fixture (A); fixed in GATE 3.
   - Where: the brief template's oracle rule (B4's).
5. **A lane writes its own Tests and Configuration rows.** (S, L)
   - Proposed: each brief's spec item names `README.md` › Tests (its tests by lane) and › Configuration (any default
     it adds or states), and the review checks both.
   - Why: GATE 3 and SPECREAD found them incomplete for four of the slice's six features.
   - Where: the brief template; the review prompt.
6. **`designs-in-specs` points at plain bullets.** (C)
   - Proposed: a row's last step may match the start of a plain bullet's text, not only a heading or a bold lead.
   - Why: R19's row could only point at §10's heading, which existed before the lane built anything, so the check
     passed for a section not yet written.
   - Where: `_method/_checks/designs-in-specs.ts` (offered to the method).

## C. The earlier fold-back's rules, checked against this work

- Slice-1's B1–B8 and slice-2's eight held. Slice-2's B1 (reviews read the design's rules one by one) cut the gate
  reads' code gaps from 3/10/2 to 1/1/1; B3 (a gate's fixes are a lane, reviewed) caught GATE 3's fractional code; B4
  (a gate ticked before the next stage) held by the check.

## D. Not proposed (to `packages/core/TODO.md`)

- MessagePack's typed columns aligned as CBOR's are (a padding count in the ext payload).
- JSON and MessagePack depth counted as CBOR's (the readers' bounds differ by spelling).
- The ref index's chunks below an id-less child keyed by position, not old index: correct, an insert re-walks the
  later siblings.
- `patch/lcs.ts`'s bounded longest common subsequence: generic, a candidate for `algorithms/sequence` (a public API).
- A float column decoded as a view pays an eager NaN scan (0.5 ms per 10^6 rows); a lazy scan needs a borrowed-column
  mark.
- The heavy S-expression read row sensitive to load (900 ms bound, 916-1225 ms under another process).
- `def/expand.ts` at 834 lines (file-size's note).

## Self-check, on the claim "these proposals make the loop truer to what was built"

1. **Assume it holds.** B1–B6 each turn one late finding into a lane's or a check's.
2. **Negated.** The late findings were rare (one a gate) and cheap to fix; adding rules costs every lane.
3. **The negated world** explains the cheap fixes; it does not explain the 4 % regression a full review passed, nor
   the scratch file committed, which no review would see.
4. **Both held.** B2, B3 and B5 cost a lane a few rows; B1 and B6 are the method's checks, offered, not imposed.

## Questions for the authors left by this close

- Which of B1–B6 to apply? Each is one decision.

## Decided by the authors

Decided by the author, 2026-12-09: "Apply all six".

Applied:
- B1 in the instance's [AGENTS.md](../../AGENTS.md) (Checks: a temporary index, `GIT_INDEX_FILE`; no reader writes in
  the repository while they run); no check's code changed (`git ls-files` reads the index the variable names);
- B2–B5 in the instance's [AGENTS.md](../../AGENTS.md) (How work happens here, item 7), for the next loop; B3 in
  reader-throughput T1 and B4 in the fixture (GATE 3), both done in this slice;
- B6 in the method's `designs-in-specs` check (a plain bullet a section by its words, read only when no heading or
  bold lead matches; five self-check cases; no instance's result worse: seq's security design resolves one more row,
  its other failure as before).
