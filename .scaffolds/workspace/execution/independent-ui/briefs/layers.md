# Lane LAYERS: imports go one way, and a check keeps it

**Size**: core. **Base**: the head the orchestrator gives (CUT and BUGS merged), on `upstream/layers`, in a worktree of its own.

**Goal**: an app takes a tree, a list, a log, the keys help or a plain command menu without the shell, the stage or a params
form. Nothing a person sees changes.

**Read first**: `.scaffolds/ui/design/independent.md`, "Layers, one way": the table decides where a thing lies. `reports/ui-c`
0.1 (the eight cuts), `ui-d` 1.2 (wrong ways) and 1.3, `ui-a` section 6 row 1, `ui-b` section 6 row 1.

**Items**, a commit each, moves by `git mv` apart from the edits:

1. **The check first**: a script in `scripts/workspace/`, run by `pnpm lint`, that reads every import of `packages/ui/core/src`
   (types and dynamic ones too) against the design's table, with today's breaches listed; the list only shrinks and is empty
   at this lane's end. Biome's own rule instead, if it can say the whole table. Proof: a planted breach of each row fails.
2. **`keys/`**: `commands/keys.ts` and its chord type; `isMenuKey` there, used by the places that write it again.
3. **`components/view/`**: rows, headings, stacks, toolbar, empty, error, footer, switch row, row's more; `view-split`, `fit`; busy
   and file drop. `ViewFrame`, `ViewHost`, `lazyView` stay in the shell. One shared row style, not the form's private sheet.
4. **`components/`**: corner stack, hover label, stage block; `floating` beside `popover`; `list-selection` out of `selection/`;
   `textWidth` in `styles/measure`; `paint` out of the tree; word matching where both the form and the menu may read it.
5. **What stands on a model lies with it**: `components/params` to `forms/`, `components/command-menu` and `command-button` to
   `commands/`, `flat-fields` to `commands/`. What a form's fields are without a params model (number field, text input, row)
   stays or becomes a part.
6. **Handed over as a prop**: what draws a legend (form), a command's options (command menu), a pane's menu (`PaneLabel`), the
   focus's return and the menu's side (status line, selection summary), the presets button (transfer function), Help's scope
   names and history's origins (the app).
7. **`playback.tsx`** split so a timeline row brings no step cards or markdown.
8. **`testing/`** opens to the workspace's tests (not published); the apps' copies of its helpers go. The look check
   (`packages/struct/viewer/_lint/visual-language.mjs`) reads Seq\* too, and undefined `--msui-*` tokens fail; Seq\*'s
   breaches are listed for lane SEQDOM.

**Checks**: the touched tests; `check edit` for ui, struct and seq; `pnpm check:workspace`; what an entry loads, before and after
(`tools/measure.mjs` of the pictures' tools). **Rules**: the loop, Always. An old path keeps no re-export: nothing is released.
**Report**, under 400 words: the check and its table, each move, the entries' sizes before and after, exceptions left and why.
