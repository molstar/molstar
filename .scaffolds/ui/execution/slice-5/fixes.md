# Fixes: slice-5's small findings

## Open

None.

## Done

From the orchestrator's look (2026-12-07, overnight; the authors' look deferred), Struct\*'s viewer with 1cbs pasted:

- Settings › Canvas › Effect order names its rows by effect id in words ("Dof"), not by the effect's own name ("Depth of
  field"): fixed by FIXES.
- Settings › Canvas's sections "Glow Light" and "Tone Mapping" in title case beside "Depth of field" (graphics' labels;
  the label rule is sentence case, styles § 2): Struct\*'s own labels, graphics untouched: fixed by FIXES.
- A parent eye's press says only one child in the status line ("Shown 'Ball & Stick'" after Components' press): it names
  the row pressed: fixed by FIXES.

From the novice pass (2026-12-07: two agents, the stories and Struct\*'s viewer with 1cbs pasted; each bug below
reproduced by the orchestrator in the pane unless marked "check"):

- A listbox (`OptionList`, many) after Shift+click keeps the focus on the anchor, not the row clicked (the tree moves
  it; M2: the cursor stays on the pressed row), so Shift+↓ then shrinks the range: fixed by FIXES-2-UI (`8dbaf3dc2`).
- The rail's Tab stop is a tab other than the selected one (`Shell/Rail` Changed: Layers selected, Home tabbable):
  FIXES-2-UI.
- The playback stepper's scene list: ↓ in its filter does nothing (only Tab reaches the list); the list opens at the
  top, the current scene out of view, Tab landing on the first: fixed by FIXES-2-UI (`8dbaf3dc2`).
- Check: a row's focus ring clipped to a line in the listbox and the scene list (a full box in the grouped list); the
  stepper's list icon looking like a trigger and doing nothing: fixed by FIXES-2-UI (`8dbaf3dc2`).
- Struct\*: a bad paste ("this is not a structure", mmCIF) says "Cannot read properties of undefined (reading 'cell')":
  FIXES-2-STRUCT.
- Struct\*: the Scene eyes expose no state (no `aria-pressed`) and two rows' eyes share a name ("Show or hide Ball &
  Stick" under Ligand and under Water): fixed by FIXES-2-STRUCT (`27aa1efcf`).
- Check, Struct\*: Home › Paste data's Data field has no accessible name; Illumination's rows look live while it is off;
  the effect order's numbers unexplained; the Visuals menu clipped at the window's right edge; Snapshots (empty) shows
  "+ Add" twice: fixed by FIXES-2-STRUCT (`27aa1efcf`).
- For Struct\*'s authors (filed in its TODO): the status toast's Undo gone in about 5 s; scene search results without
  their parent; the state tree's "String", "CIF File"; Lighting's Shadow beside Illumination's Shadow enable; no
  state-snapshot command in the palette; a second copy of a structure loaded without a word; the inspector cramped at
  1024 × 768.
- Asked of the authors (gaps): Shift+Home/End as moves; a select opening with the focus on its option, not its search;
  "⌘F", "⌘K" captions under the key exception; a partly hidden parent's eye reading as hidden.

- From slice-4: `Tree` and `VirtualList` have no Shift+↑↓ extend (`ListSelection.extendFrom` is there for them):
  GRAMMAR.
- From slice-4: Struct\*'s UI for graphics' modular render passes (origin/master, `5031dda0e`): done, PASSES
  (`a26a799af`).
- From slice-4: the test setup's sheets flattened for jsdom (the shipped CSS unchanged): done, SHEETS (`739f23ccf`).
- From slice-4: Molecular Surface's quick Size row hidden while only its mesh draws (the authors, 2026-12-07): done,
  ADOPT (`16c5b46aa`).
- From slice-4's fold-back: B1's axe rule (NAMES, `0cb2b028a`) and B2's shared table (GRAMMAR): done.

## Carried

- From slice-4: the package's domain words and the tests' and stories' domain fixtures: done, MOVES (the words design
  agreed at GATE 1; every fixture, the authors).
- To slice-6: `scene-tree.ts` past 800 lines (856: its picking into `scene-pick.ts`, ROWS named the cut); the fold-back's
  B1 canaries (axe's, the allocation guard's, the sheets' parse); the scene tests' `rowsUnder` copied in three files (a
  shared Struct\* test helper needs an export entry); CROP's two nits (the saved line naming one side's cut when both
  are cut; the restore reaching the story model's `sync` by a duck-typed cast); CANVAS's residual (an undo back to the
  first move's order while a second is in flight, noticed only when the sends settle); two order-dependent flakes seen
  once each in lanes' runs (ui's `toolbar-menu.test` "leaves no listener… while paused"; Struct\*'s
  `hover/_test/numbering.test.ts` EC-327); Struct\*'s plugin size row `engine, default` (1402.2 against 1393 kB since
  origin/master's merge).
- To slice-6, the authors' questions not yet answered (`gaps.md`): Shift+Home/End as moves; a select opening with the
  focus on its option; the "⌘F", "⌘K" captions under the key exception; a partly hidden parent's eye; an eye's name
  and `aria-pressed`; the inspector header's eye; the screen-effects extension's effects and shader backgrounds in
  Struct\*.

## Fixed
