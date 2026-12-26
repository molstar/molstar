# Review: the CDN entry's plan, second round (2026-12-25)

A design read of [the draft](../drafts/cdn-and-call.md); the shape holds. To mend before building, worst first:

1. `molstar.Viewer.create` on the new script, an agent's first line from 5.x, fails without our message.
2. `molstar` as a bare name (esm.sh, `/+esm`, `molstar/lib/…` from npm) is not covered.
3. The README comes last, but is what an agent reads: it belongs to the first step.
4. The entry names things that do not exist, and leaves out `createMount`, `Parts`, `MolViewSpec`.
5. Hints tell a CDN page to import packages it can't.
6. `mountSequence` depends on the order of the scripts.
7. More example files moved than the seven of `examples/mvs/`.
8. A page that can't reach the databases should say so.

Decided: the start's shape (one file, few, or flat) by measurement; the guide script and the sequence's plain script not in the first version; panels stay if they cost under 150 kB.
