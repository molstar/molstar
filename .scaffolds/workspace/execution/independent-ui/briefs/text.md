# Lane TEXT: one rule for cut text, one scroll bar

**Size**: core. **Base**: the head the orchestrator gives (FLOAT merged), on `upstream/text`, in a worktree of its own.

**Goal**: a name that does not fit is cut one way everywhere, and what scrolls shows one bar.

**Read first**: `independent.md`, "One rule for cut text"; `reports/ui-c` section 2, decisions 5 and 6; `ui-d` section 4 row 1 and
decision 5; `findings.md`, the base's faults named TEXT.

**Items**, a commit each, red test first:

1. **`styles/cut`**, one helper: after a whole word, then "…"; what trails is dropped whole before the name; a name of one word is
   cut inside; the whole in the tip, for touch and keyboard too. Works for scripts without spaces.
2. **Its users**: rows, view headings, tabs, the status line, cards, form labels. Lists of many rows by CSS alone, one name a row.
   The fade's rules go; the styles spec says one look.
3. **`ScrollArea`** in menus, select, popover, command menu, stage, bands, compact sheets and markdown; it hands the wheel on at its end
   in a page or a band. A bar never lies over text.
4. **Measured**: a tree of 100,000 rows and a log scroll no slower than the base, no layout read a row; a resize reads once.

**Files**: `packages/ui/core/src/{styles,components,status,shell,stage}/`, Struct\*'s band and its styles.
**Checks**: touched tests; `check edit` for ui and struct; `tools/measure.mjs`; all pictures: names in "…" and the bar may differ,
nothing else. **Rules**: the loop, Always.
**Report**, under 350 words: the helper's contract, users moved, places left to CSS and why, times, differing pictures in groups,
the changelog text.
