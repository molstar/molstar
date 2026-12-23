# Lane SLIM: no bloat

**Size**: normal. **Base**: the head after FIX, SEQCMD and NOVICE's fixes, on `upstream/slim`, in a worktree the orchestrator gives.

**Goal**: Struct\* loads no more at its start than on the base, and nothing is in the branch that nobody needs.

**Measured** (minified and gzipped, the built app, base `3e86572a9` against `21f6f662a`): what the page loads at its start 5846.3 and
1887.2 kB, then 5920.0 and 1924.7; every script and sheet of the app 20703.5 and 6705.4, then 20948.4 and 6814.1.

**Work, in this order**

1. The start: which modules came or grew (a build with its module sizes, both commits). What the start does not need is loaded when it
   is used; two ways to do one thing become one. Never a feature, a fix or a look taken away for size.
2. Exports, options and parts of `packages/ui/core` that neither app, no example and no story uses and the design does not name: gone.
   What the design names stays though no app here uses it.
3. Tests, only those not needed: one that another catches (shown by breaking the code: both red), one of a thing that is gone, one that
   says the code again. In doubt it stays. `kept-layouts.json` is written compactly; its cases stay.

Notes, reports and specs are not counted.

**Checks**: `check edit` for ui, struct, seq; the size bounds, lowered to what is reached; the app's start measured again; pictures of
both apps the same.
**Report**, under 250 words: the sizes before, after and the base's; what went; what of the growth stays, and what it is for.
