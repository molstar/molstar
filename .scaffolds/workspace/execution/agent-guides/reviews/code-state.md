# Review: `State.transaction` reverts for its own failures only (2026-12-25)

The rule works and its tests catch the old behavior. With a builder, worst first:

1. All open transactions share one record of failures: a run is failed for the cell of another that is open beside it.
2. A cell broken and mended in one run still reverts it.
3. A failure of an earlier inner transaction, or from before a later one began, counts for the wrong one.
4. `keepErrors` loses against an earlier plain failure of the same cell.
5. Cancelling leaves the cell "Aborted" after the revert (on master too).
6. Two overlapping runs, the good one ending first: the other's work is lost and nothing says so (on master too). Not now: an update must know its run.
7. The spec's reason is not what the code does.
8. The classic UI: a preset with one component that fails keeps the rest now. Meant so: the code takes the failed one away on purpose. To be run, not only read.

Cure of 1 to 3: a record for each transaction.

1 to 5, 7 and 8 are built the same day (6 is in `.scaffolds/core/status.md`), each test seen red first; being read by another. The classic preset was run: one failing component now leaves
the rest, in one undo step.

Second read: 40,000 random walks against a model, no difference; no undo step is lost. Two rests, being built by the reader: a failure an open document keeps still takes back the
edit after it, and of two overlapping runs the first to end closes both (on master too).

The first is built and tested through a real session; the second is not: four managers of the engine rely on it as it is (`.scaffolds/core/status.md`). Closed.
