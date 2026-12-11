# FIXES (strong): the authors' GATE 2 items

With `common.md`. Alone; no lane beside you. Model: strong.

1. **The line's subject as a prop** (`shell.md` D3 "The subject": `ToolbarLine.subject?: LineSubject`). Today an app
   composes it through `lineSubject(...)` from `stage/toolbar-line-subject.tsx`. Make it the line's plain prop: the
   line draws the subject when given, its types and defaults as now (`LineSubjectMinWidth`, `LinePriority.subject`,
   `keep`). The separate module may stay as the subject's own file the line imports, but no call the caller makes. Move
   every caller (stories, tests, Struct\*'s and Seq\*'s if any) and the stage spec (stage › 3.2). Size: the stage view
   stays under its bound, 236 kB (report the row).
2. **Split `packages/ui/src/shell/shell-model.ts` (828 lines)** by what changes together (for instance the band cap,
   order and handle/home bookkeeping out of the model's core), each file under 800 and with room. A pure move: no
   behaviour changed, public names and exports unchanged (re-exported where the package's exports reach them); the
   shell spec's file table updated.
3. **Split `packages/ui/src/stage/toolbar-line.tsx` (815 lines)** the same way (for instance the fit by priority, the
   overflow menu's rows, the face), the stage spec's file table updated.
4. **A submenu built when it opens**, typed: `ContextMenuItem.items` may be a function returning the rows, called when
   the submenu opens (once per open), the row drawing its chevron without calling it. Replace the `Proxy` in
   `components/tree/move.ts` (`lazyItems`) with it. Spec: context-menu's section on submenus, a bold lead
   "**A submenu built when it opens**". A jsdom test that the function is not called until the submenu opens.

Items 2 and 3 are pure moves: show it (the tests unchanged and green; `git diff --stat` and the moved code compared).
Tests: `pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq --maxWorkers=2` at the end.
