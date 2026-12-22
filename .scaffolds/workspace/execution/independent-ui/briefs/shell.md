# Lane SHELL: the shell as a core with parts

**Size**: core, in two halves on one branch, each reviewed. **Base**: the head the orchestrator gives (FLOAT, TEXT merged), on
`upstream/shell`, in a worktree of its own.

**Goal**: an app takes docked panels alone, changes the layout for a while and gives it back, and knows who changed it.

**Read first**: `independent.md`, "The shell is a core with parts"; `reports/ui-a` whole; the shell's specs.

**First half**, a commit each, red test first:

1. **Holds**: `shell.hold(name, change)`, `release()`: gives back what it changed but what the person moved since; never saved;
   several at once, released in any order. The crowded rule is one.
2. **Who did it**: `by` on every change, to `onChange`. Struct\*'s busy flag goes.
3. **The core and its parts**: `bands`, `windows`, `layers`, `placements`, `rail`, `compact`, `dragging`, each a value with model, view
   and words, its styles in its own sheet; `standardParts()` in its own entry; what a missing part refuses, it says.
   Proof: the core's size alone, and no part's code or style in it.

**Second half**:

4. **The main area is a frame**: strips around all its panes, `paneRects`, `layer`.
5. **A view's place remembered** in the layout, forgotten by a reset. Struct\*'s pane places and strip sizes go; an old saved
   layout still opens.
6. **A `bare` strip** (Struct\*'s `:has()` rules go); the canvas's element from the stage; a key on every tab.
7. **Tabs**: a count beside the name, names clear of each other at 390 px. **Targets** of at least 24 px.

**Files**: `packages/ui/core/src/shell/`, `stage/`; Struct\*'s layout, bands, panes, theme and viewer.
**Checks**: touched tests; `check edit` for ui and struct; the dock's browser cases; by script: drag, float, reset, 390 and 800 px,
a saved layout of the base opened; all pictures. **Rules**: the loop, Always.
**Report** a half, under 350 words: the types as built, sizes of the core and each part, what left Struct\*, differing pictures, the
changelog text.
