# Lane SEQDOM: Seq\*'s panels are the library's

**Size**: normal. **Base**: the head the orchestrator gives (SHELL, TOOLS merged), on `upstream/seqdom`, in a worktree of its own.

**Goal**: what Seq\* shows beside its canvas is made of the library's parts, so it has their focus, tips, scroll bar and theme.

**Read first**: `independent.md`; `reports/ui-d` sections 2 and 3; Seq\*'s `_spec/{behaviors,composition}.md` and `AGENTS.md`;
`findings.md`, faults named SEQDOM.

**Items**, a commit each, red test first where a behaviour changes:

1. **Keys and gestures**: `behaviors/keys-panel-dom.ts` becomes the library's key help, fed with Seq\*'s table of bindings. A
   gesture that is no key is said there too.
2. **The hover card** (`mount-hover-card.ts`) on the floating card of FLOAT; it never takes the pointer from the canvas on
   its way, and follows no slower than now.
3. **A count on a toolbar button** (`mount-hidden-tracks.ts`) is the library's badge. Header buttons (`header-parts-dom.ts`)
   take the library's arrow keys and the Escape order of INPUT. The eye menu of a legend has a title.
4. **The genome ring's legend at 420 px**: name why it comes on some loads only; then it is there on every load, or never by a
   rule that is written down.
5. **The legend** (`mount-legend.ts`), last: measure the library's legend first with Seq\*'s largest set of rows (built, drawn,
   allocated as rows scroll). As fast: move it, and the library's gains stepped ramps, size keys, "+n more" and a one-line form,
   general ones. Slower: leave it, with the numbers in the TODO.

A part that needs something Seq\*'s own gains it in general words, or stays where it is, with the reason.
**Weight**: what `@molstar/seq-viewer` loads alone, before and after each item; more than 10 % in all is said before it lands.

**Files**: `packages/seq/viewer/src/`, `packages/ui/core/src/components/`. Not: Seq\*'s renderer.
**Checks**: touched tests; `check edit` for seq and ui; `test:perf` cases of what is touched; pictures in every theme; by script: the
panel opened by key and left by Escape, a card followed, arrow keys in a header, a legend at 420 px over ten loads.
**Rules**: the loop, Always. **Report**, under 300 words: items with proof, lines gone, weights, differing pictures, the
changelog text.
