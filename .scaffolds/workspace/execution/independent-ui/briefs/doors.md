# Lane DOORS: what a part brings along

**Size**: normal. **Base**: the head the orchestrator gives (CMD, FIELDS merged), on `upstream/doors`, in a worktree of its own.

**Goal**: a page that takes one part loads that part.

**Read first**: `reports/ui-d` 1.2 and decision 3; the package's `package.json` and `_measure/`; how `styles/` registers.

**Items**, a commit each:

1. **One icon** by itself, in JSX and as an element without it; the set is not loaded for it. Seq\* uses it instead of the
   generated files.
2. **`sideEffects`** names the modules that register styles or elements, completely: a test reads the sources for such modules
   and fails when one is missing. Proof with a bundler: a built page has its styles; an unused import leaves nothing.
3. **Commands without `ParamDefinition`**: arguments are plain fields (`commands/fields`); the reader of core's definitions is in
   `forms/`, given to the manager by the app. Struct\* gives it.
4. **No barrel of core** imported (`core/util`, `core/util/color`); a lint rule keeps it for this package.
5. **A size bound** a door: icon, button, tree, commands, form. The bounds already red on the base are set by what is measured,
   with their reason. Then the merge checks of ui, struct and seq run the size scripts (`merge` in each `check.json`), and a
   planted breach fails there.

**Files**: `packages/ui/core` (`package.json`, `icon`, `commands`, `forms`, `_measure`), the imports in Seq\* and Struct\*.
**Checks**: touched tests; `check edit` for ui, seq, struct; `pnpm check:workspace`; `tools/measure.mjs` against the base's numbers.
**Rules**: the loop, Always.
**Report**, under 300 words: a table of doors before and after (kB minified, gzip), the exceptions, the changelog text.
