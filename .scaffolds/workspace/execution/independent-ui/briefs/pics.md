# Lane PICS: both apps before the change, in pictures and numbers

**Size**: normal. In the work's worktree; writes nothing into the repository.

**Goal**: at any later time one command takes the same pictures and measures of the apps as they were and as they are, and
says which pictures differ.

**Read first**: `reports/ui-d-apps-runtime.md` sections 1.2 and 8; the plan's Stage 0; `packages/ui/core/_measure`,
`packages/struct/_measure`, `.scaffolds/*/_skills` for how the stories and the app are looked at by script.

**Items**:

1. **Static builds of the base** (`origin/master`'s code is this branch's now, only `.scaffolds` differ): the Struct\* app and
   Seq\*'s Storybook, kept outside the repository, each served by a small static server on a free port (never 1338).
2. **`shots.mjs`**: headless Chrome (playwright or puppeteer as the repository has it, the system's Chrome), the ten-minute
   list: Struct\* with 1CBS and a large many-chain entry, each theme, sequence band open, a context menu, a select, the
   command menu (list, a command open, find), the export and a volume inspector, Help's keys, settings, log, history,
   800 and 390 px; Seq\* stories: a protein with many rows, a small genome ring, legends, hidden tracks, the keys panel, a
   hover card, two themes. Data only from local files (intercept requests; the repository's fixtures). Settled frames:
   the same picture twice in a row before it is kept.
3. **`compare.mjs`**: before against after, a list by size of difference with a side-by-side sheet of those that differ. Two
   runs over the same build differ in nothing (or the noise is named and masked).
4. **`measure.mjs`**: the bundle sizes (`_measure/sizes.mjs` of each package), what one entry loads (icon, button, tree, log,
   command menu, shell, params form, commands: minified and gzipped by esbuild), a menu's opening time, the frame times
   of a long list scrolled. Saved as JSON.
5. **A page error or a warning in the console** in any of it is listed.

**Files**: all under the folder the orchestrator names. **Report**, under 300 words: the commands to run, where things are,
the numbers, what could not be pictured, what looked wrong in the pictures (look at them).
