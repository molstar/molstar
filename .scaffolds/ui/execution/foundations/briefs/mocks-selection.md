# Lane MOCKS-SELECTION: one selection grammar, one context menu by kind, find

**Model**: fast (a closed list of gestures). Shared rules: [README](README.md). Beside you: MOCKS-SHELL, MOCKS-DOCKING,
MOCKS-KEYS.

**Why**: gate 0b plays the menus-and-selection draft before it is agreed.

**Read first**: [design/menus-and-selection.md](../../../design/menus-and-selection.md) (M1–M5);
`packages/ui/src/components/context-menu/_spec/README.md`; `packages/ui/src/components/tree/_spec/README.md`;
`packages/ui/src/commands/_spec/README.md` §5 and §7. Use `Tree`, `openContextMenu`, `commandItem`, `CommandMenu`
where they do the job; the grammar, the routes, the selection bar and find are the mock's.

**Items**, a commit at each (folder `mocks/selection/`):

1. **Grammar**: a tree of files and a flat list over one selection, with a stand-in canvas of shapes; click, Shift
   (range from the anchor, over the filtered rows), Mod (toggle), Mod+A, Escape (clears, then nothing); members lit in
   both lists and on the canvas; a hover on a canvas shape lights its row. Proof: story, twin (each gesture).
2. **SelectionBar**: the bar with its count and words, Narrow to per kind for a mixed set, two actions with reasons,
   ⋯ for the selection's menu. Proof: story, twin.
3. **ContextMenu**: the same menu on a row, on a legend's entry and on a canvas shape (by kind: file, folder, shape);
   nine rows then More…; a greyed row with its reason; the selection's menu when the thing is selected; widen and
   narrow in the title row (a path folder › file › line) and Alt+↑ ↓ while open; a held press on touch. Proof: story,
   twin (kind routing, the selection's menu, More…).
4. **Find**: two find sources ("Files", "Symbols") in the command menu: the query box over the list, captions with
   counts, Show all past eight, a row's pick and its menu. Proof: story, twin.
5. **Breadcrumb**: the path as a breadcrumb, cut from the middle at a narrow width. Proof: story.

**Stop when**: as the README says.
