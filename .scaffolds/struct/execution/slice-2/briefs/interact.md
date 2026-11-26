# Lane INTERACT: the canvas's clicks, picking levels, the toolbar, Show as

**Model**: strong. **Owner**: HOVER's agent, resumed (the bridge, picking, the hover label are yours). **Base**:
`struct-viewer` (`git reset --hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch
names, or a later one; stop otherwise). Branch `struct/interact`. Beside you: EXPORT (the export view, the rail's Export item); CLIPPING in review (its `ToolChip` and the measure
tool's kinds on the toolbar: merge `struct-viewer` when it lands, and keep your toolbar's More menu holding its Measure).

**Why**: the author's batch, 2026-11-26, the app on 1TQN ([fixes.md](../fixes.md) Open, the batch's INTERACT lines):
"clicking on empty part of the canvas complains about empty selection" ("'selection' selects nothing in the
structure", Retry, Show); "even though i select chain granularity, it still only highlights residue"; "the select
granularity is missing the 'all instances' option" (Prism's picker: All instances › Atom, Residue, Chain); "the spin
button dont really like that. also why it's not possible to switch between the select mode and interactive mode on the
toolbar?"; "the 'canvas settings', and spin i would probably hide behind the ... menu; maybe measure too? to keep it
minimal? maybe we just need the interact / select mode, reset camera and then rest under the 'more' menu?";
"spacefill isn't really spacefill, but just dots" (after Show as Spacefill from the selection bar); and a "No
structure or component '<ref>'" error after a scene action.

**Read first**: interaction.md (modes, the pointer bindings, granularity per gesture, the canvas toolbar's level
badge), views.md › Stage (the toolbar), selection.md; the plugin's `selection/` (pick, granularity), `core.behavior.*`
bindings, `features/hover/`, `representation.set` and its type params; the viewer's stage toolbar (`views.tsx`,
`viewer.tsx`), the selection bar; v5's and Prism's picking-level menus (Prism: "All instances" group; v5: the
granularity select with its instance option) and v5's toolbar (`packages/plugin/ui/src/viewport/`).

**Items**, a commit at each, a test each that fails on the parent:

1. **A click on empty canvas** does what v5 does, never an error: in Interact mode it resets the camera (v5's
   `clickResetCameraOnEmpty`: a click on nothing resets the camera focus), in Select mode it clears the selection with
   its Restore toast (v5 resets there on a right or mod click: keep that too); a **double click on nothing resets the
   camera in both modes** (the author, 2026-11-26: "double click on empty space resets camera?"; today
   `canvas.dblclick` runs `focus.set` with no target). The bindings table and interaction.md amended. Proof: plugin tests for both modes.
2. **The hover and the selection follow the chosen level**: Chain highlights and selects the chain; every level in
   the menu (Atom … Structure, Operator) checked through the canvas host. Find why Chain highlights a residue (the
   hover's level, the remap onto the root, the level set only for `select`). Proof: tests per level.
3. **All instances**: the level menu's "All instances" group (Atom, Residue, Chain across every instance/operator, as
   Prism and v5), in the plugin's granularity and the menu. Proof: tests on an assembly.
4. **The toolbar, minimal**: Interact | Select as a mode switch on the toolbar, Reset camera, then a More menu holding
   Spin, Canvas settings and Measure (and the rest the toolbar had); the level badge stays beside the mode. The design
   (views.md › Stage) amended with the author's words. Proof: jsdom tests; the layout check.
5. **Show as Spacefill draws spacefill**: find why the selection bar's Spacefill gives dots (type params, size
   factor, a `replace` on the wrong representation); every type from the bar draws as the same type chosen in Scene's
   inspector. Proof: tests comparing the params of each type from the bar and from `representation.add`.
6. **Stale refs**: the "No structure or component '<ref>'" error: find the action (likely a scene row's or a focus
   row's after a rebuild) and fix its cause (resolve by target, not a stale ref). Proof: a test reproducing it.

7. **Every kind of pick hovers and labels** (the author, 2026-11-26: "no hover label on volumes. do we have default
   label provider for all types of loci?"; no: `selection/pick.ts` `pickAtoms` keeps only atoms and bonds, so a
   volume's, a shape's or another kind's pick is dropped before the hover, and `engineLabels` only sees atom picks):
   the hover carries any engine loci; atom-level targets stay as today; other kinds are highlighted on the canvas and
   labelled by the engine's label providers as the default for any loci (v5's `LociLabelManager`), with the plugin's
   own lines where it has better words (a volume: its name, the value at the point, the iso level). A click on a
   non-atom pick does what v5 does (nothing or its own action), never an error. Proof: tests for a volume, a shape
   and a fallback kind.

8. **A right drag pans, it never opens the menu** (the author, 2026-11-26: "right click + drag moves the structure,
   but also shows the context menu"): the canvas menu opens on a right click within the click slop (`isClickMove`, the
   one click rule, ENGINE2's `clickSlop`) and on a long press, never after a drag; the browser's own menu suppressed on
   the canvas in both cases. Proof: tests through the canvas host (a right drag past the slop opens nothing; a right
   click opens the menu; touch long press).

9. **The command menu closes however focus moved** (the author, 2026-11-26: "it's very hard to close the command
   menu if it doesn't have focus (Esc doesn't work) and the only two ways to close it are to give it focus back and
   click ESC or to click to 'open' button again"): as a shared rule for the stage's overlays (ui's commands and
   stage): Esc closes the topmost open overlay wherever focus is in the viewer (a text field's own Escape first, once),
   and a press outside it (the canvas, a panel, the toolbar) closes it without acting on what was pressed, except a
   drag on the canvas, which turns the camera and leaves the menu. One Escape order for the viewer, written down
   (the tool's drag, then the tool, then the topmost overlay, then a panel), shared with CLIPPING's Esc. Proof: jsdom
   tests (focus on the canvas, in a panel, in the page; a click outside; a canvas drag).

**How**: fixes fit the architecture (bindings, the bridge, ports, commands); headless first; v5's and Prism's behavior
as the bar; the layout rules; nothing new in the minimal spec (the row at +139.9 of +145 kB); code and specs cite spec
sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/interact`. Touches the plugin's `selection/`, `features/hover/`, `core` bindings,
`representation`, the viewer's stage toolbar and selection bar, their tests and specs, interaction.md's and views.md's
lines. Headers: the repository's rule (`@author` of the git user, year range to 2026). Hot files never staged: the
lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`. Never `git stash`. Write only in
your worktree and your own temporary space. Never touch the network. Don't use the browser pane. Leave nothing
running.

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks), `pnpm check:layout` alone at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why), or a fix needs an engine change.

**Report** (under 450 words): commits; each item's cause and proof; checks with exit codes and counts; the changelog
text; what to look at in the pane (click empty canvas in both modes, hover at Chain, All instances on an assembly, the
toolbar, Show as Spacefill).
