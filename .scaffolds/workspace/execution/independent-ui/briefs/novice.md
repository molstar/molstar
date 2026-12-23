# NOVICE: a third app from the entries and specs alone

**Size**: small, one pass. **Base**: the head after FIX and SEQCMD, on `upstream/novice`, in a worktree the orchestrator gives.
Nothing of it is merged: what comes back is a list.

**Goal**: find where someone who knows neither Struct\* nor Seq\* is stopped, misled or made to take more than they need.

**You may read**: `packages/ui/core/README.md`, its `package.json` exports, every `_spec/` in it, the types and doc comments of what the
exports name, its stories. **Not**: `packages/struct`, `packages/seq`, `apps`, the designs and plans under `.scaffolds`, and the
library's own source below its entries. Each time you had to look there all the same is a finding: say what for.

**Build**, in `examples/ui-novice` (never committed to the main branch), each part a page of its own, in this order:

1. One button with a tip and a menu on a plain page: no shell, no theme file beyond what the README asks for.
2. A page with a table of 50 made-up rows, a find field over it, a card floating at the row under the pointer, and undo of a deleted row.
3. A small app in the shell: two views, one of them with two plain 2D canvases side by side, a toolbar, four commands with keys,
   a view of its own floated by the person and kept over a reload, a message with Undo.
4. The app of 3 in a host's page: beside other content, in the host's colors, taken off and put back without a leak.

**Note as you go**: the step, what you looked for first, where the answer was, what you guessed wrong. Weigh each page, minified and
gzipped, against what the specs promise.

**Checks**: each page by script in headless Chrome, by mouse and by keys, light and dark; no console message. Nothing heavier.
**Report**, under 400 words: what stopped you; what misled you; what was missing; what weighed too much; what read well. The worst
first, each with its file and the sentence or name that would have helped. Polish apart from failures.
