## UI: the shell

- Titles, tabs and other strong labels use weight 500 (was 600, which drew Helvetica Neue's Bold on macOS); a view's
  title is 12 px, as a tab is (was 14).
- The button that brings the rail back shows the app's own Home icon (its view at the rail's head); the Mol\* star only
  for an app without one.
- The active pane's accent line is off by default; an app names the panes that are peers (`ShellView`'s `paneMark`), and
  the line shows only while two or more of them do. A panel beside the content no longer draws it.
- The main area's panes keep the content at its least size when a view is split or moved into it (they were clamped
  only on a resize).
- A docked group with nowhere to fold to no longer disappears when its open tab is pressed; a stored layout holding one
  folded comes back unfolded.
- A view moved back into a folded group after a layout is restored shows its body again.
- The layout gains edge containers at the left, right and bottom (`home: 'left' | 'right' | 'bottom'`,
  `ShellOptions.sizes`); a stored layout of the earlier version is refused and the default taken.
- One checked move: `DockTarget` (`tab`, `split`, `edge`, `region`, `float`), `ShellModel.move`/`moveGroup` returning a
  `Refusal` with its reason; `dock`, `float`, `split` build one.
- Chosen views move: `ShellOptions.moves` (`chosen` by default, or `all`), a view's `moves` (where it may go, `join:
  false` for a view that stands alone), `ShellOptions.locked`; the person's acts are said by `{ by: 'person' }`, the
  app's own calls still place any view.
- ✕ hides a view where it is, in every place (the rail's group too); Put back returns it there.
- The layout's undo: `undoLayout()`, `view.undo-layout` (mod+alt+Z), the last 20 of the person's layout changes.
- Struct\*: the panels an extension contributes are the person's to move; the viewer's own stay where they are.
- Named layouts from the app (`ShellOptions.layouts`, `applyLayout`, `view.layouts`); Reset layout is one undo step and
  keeps late views at their homes; Reset location puts one view back at its place (`resetLocation`, `atHome`,
  `view.reset-location`).
- Folded parts draw as little as they can: the right column folds into the rail, the left to a 28 px strip of its views'
  buttons, the bottom group to one button (in the rail's foot, or a handle at the main area's edge, `bottomFold`), a lower
  group to its header; `fold`, `unfold`, `rest`, `wake`, `reveal`.
- A view's header ends with ✕ (hides it in place) and a fold button; Put back is in every ⋯ and the rail's foot; views
  show badges (`ShellViewDef.badge`).
- Views move by one drag onto a target: a tab, a header, a rail button, an edge button or a group's header shows every
  group's compass, the shell's edge guides and the rail's slot, with a preview and its label; refused places say why;
  the drop is one undoable move; a long press starts it on touch. A window's header moves it and docks it only on a
  guide. `ShellOptions.dropOutside`.
- Move to › in every view menu and `view.move` list every place a drag offers, in words, with the drag's preview on the
  active row; the view menu gains Reset location and Layouts ›; a docked group's hairline is drawn toward the main area.
- A view the person cannot remove (`ShellViewDef.removable: false`): no ✕, no Remove from layout; it still folds. In
  Struct\*, the viewer's own views are not removable; the panels an extension contributes are.
- Clearer words for refused places (every one says why), an edge's group named by where it lands ("New group in the
  left column"), a removed view announced with its way back, a locked layout said in its menus; the rail's Hide has
  its own icon.
- The shell's drag loads on its first use (a press on a tab or header, Move to, or when the browser is idle), keeping
  about 26 kB out of the shell's first load; a command's palette presets can say they changed
  (`CommandDefinition.presetsChanged`).
- `keepLayout` restores a stored layout once and writes it after a debounce; a window's last place is kept with the
  layout (a free corner otherwise); a group whose open view goes away shows the one before; `lazyView` loads a view on
  its first show with a Retry line; `ordered` and `overridden` order contributed parts; a section list says when it is
  empty (`ShellSection.count`).
- `ShellOptions.docking: 'over'` lays the main area under the docked parts, so a scene keeps its size as parts open or
  fold; `ShellModel.free`, `freeInsets` and `contentRect` say the part no docked part covers; `focusOnPress` (on in
  `over`) focuses the content's group on a press it does not take.
- `ShellModel.place(ref, placement, side?)` shows a view beside the content, over it or in its place, or takes it off;
  a view can refuse a placement with its reason (`ShellViewDef.placements`), shown greyed in `view.place` and Move
  to, which now holds the placements; Escape removes a view over the content; `PaneLinks` marks panes kept in step;
  `placementItem` and `paneToggle` make toolbar items for a view. In `over`, panes beside the content stay inside the
  free rectangle.
- The stage gains `ToolbarLine` (one line over the content: the chip, tools, options and view, fitting by rule into a
  View menu or one menu, never a second line; an optional idle hide), `CornerStack` ("N more" and "Fewer") and
  `relayHover`; its slots are one line each, cutting instead of wrapping, and keep to `insets` on all four edges.
- Bands: a view laid along an edge of the content, over it or pushing it (`place(ref, 'band', edge)`), sized to its
  content up to a share of the main area, with little chrome, folded into a corner stack taking no room, placed by
  drag or Move to. The region's `top` home, `TopMode` and `toTop` are removed: a band at the top replaces them.
- Layouts marks the layout applied until the person edits it; a window moved by keys steps 8 px (Shift 32) and says
  so; at narrow widths a tab's title ends in an ellipsis with its ✕ whole; the drop preview's wash is a light tint on
  any canvas. `keepLayout` waits on the timers it is given.
- Struct\* viewer: its tabs give way by the shell's history, its order lists and overrides use the shell's `ordered`
  and `overridden`, its lazy panels show the shell's "could not load" line with Retry, its sequence band's fit, cap,
  kept size and hover relay are the shell's bands', and Back, Reset layout and Undo layout are the shell's commands (a
  reset can be undone, the panes' places with it).
- Struct\* viewer: its kept layout runs on the shell's `keepLayout` over a port on the plugin's `layout` store
  (`PanePlaces`, `layoutStore`), each pane's place beside it, on the viewer's timers; an embedded viewer keeps nothing.
- A band's end shows only its fold button and, when its menu has more rows, ⋯ (no title; Fold no longer repeated in
  the menu), placed where the view says (`ShellViewDef.band.end`); a folded band's button is drawn whole in the
  stage's top-right column.
- Struct\* viewer: the sequence band takes its own room above the canvas again (a band that pushes), so a
  structure's framing never goes behind it.
- Type: section headers, the one action and other strong labels are back at weight 600; a view's title, its header
  and its tabs keep Medium (`--msui-weight-title`, 500). `.msui-muted` draws secondary text in the muted ink (it was
  used but never defined, so descriptions and notes drew at full ink).
- A view's toolbar item never presses into nothing: it takes the first placement the view allows, or says why not;
  when the side columns crowd the main area under its least width, the column opened last folds (a narrower window's
  fold comes back by itself when there is room).
- Menus: rows that can run read in the text ink (not the muted one); a choice menu opens with the focus on its checked
  row, and opening a menu never previews a row. A cut item's tip shows its whole text, wrapped. A band at the left or
  right shows its view at the band's full height.
- Selection: `ListSelection`, one selection grammar for every list over the app's own selection (click, Mod to toggle,
  Shift for a range from an anchor, Mod+A, Escape; a Mac's ⌃-press left to the context menu), and `PickPath`, a pick
  that widens and narrows along a path with no second click.
- Keys: a command can work only in a context the app turns on (`manager.contexts.enter`, a command's `context`, and
  `yields` to hand a key it cannot run to the next); Help lists a key once with each context's command. Escape is a
  ladder (`escapeLadder`), and with the focus on the page it reaches only the shell last used. `parseChord` and
  `fieldKeepsChord` are public; a text field keeps undo, redo, select all and the clipboard chords.
- Context menus by the kind of the thing (`ContextMenus`, `installMenuRoutes`, `openRouteMenu`): one menu on every
  surface, routes per kind with contributors, nine rows then More…, the selection's menu, widen and narrow in the title
  row (Alt+↑ ↓), a menu from a held press (touch and pen); a row's ⋯ opens the same menu; a submenu opens on the side
  with room, never over its parent.
- `SelectionBar` for a stage's row slot: the selection's count in the app's words, focus, clear, Narrow to per kind,
  the app's actions with their reasons, ⋯ for the selection's menu. Find in the command menu: sources by prefix,
  answers grouped with counts and Show all, each source searched on its own and cancelled when the query changes.
  `Breadcrumb`: a path's steps cut from the middle when they do not fit.
- Lists select many the same way: `Tree` takes `selection` (a `ListSelection`) in place of `selected`, with `hovered`
  and a row's `lit`; `selectionOfOne` keeps a list to one picked row. `VirtualList` and a multi `OptionList` take a
  selection too (the list's grammar over the rows it shows). Members draw as one block in the selected fill, with no
  box or edge; the focus ring is on one row.
- Docking: a band's view can be dragged by its fold button to any target a view's drag offers (a click still folds).
  The drag's guides keep clear of the stage's chrome (a tool's chip, the bottom row's chips) instead of lying over them.
- Struct\* viewer: the canvas's atom and canvas menus are routes by kind on `@molstar/ui`'s context menus (an
  extension adds rows to a kind); Escape's order is an escape ladder (the same order); `chordOfId` is gone from
  `@molstar/struct-plugin/features/keys/keymap`: use `parseChord` from `@molstar/ui/commands/keys`.
- Struct\* viewer: a right-click where the atom under the pointer is selected opens the selection's menu (Focus, Color…,
  Show as…, Hide act on the selection), its title row narrowing to the thing's own menu (Alt+↓); the canvas's menus
  show nine rows, the rest under More…; a scene node's Focus focuses the selection where the node holds part of it.
- The selection bar is a toolbar (one Tab stop, arrows), its actions described for screen readers, its menu's side
  and a keyboard opening told to the app; a notice that offers an action (Undo, Restore, Retry) has a ✕; a menu takes
  the theme of the part it opens from; a lit row has its own step (`--msui-control-lit`); text fields keep ⇧⌘V.
- Struct\* viewer: the selection bar is `@molstar/ui`'s `SelectionBar` (one Tab stop, arrows, its actions
  described); its text fields keep the shared editing chords; the Restore notices (a cleared selection, a removed
  snapshot) have a ✕, the focus staying in the viewer; the stage keeps the scale bar clear of its bottom row.
- Struct\* viewer, Snapshots: Remove from a row's menu and Restore keep the focus in the list; a new snapshot never
  repeats a name or key, a removed one that can still be restored included.
- The status line's ✕ keeps the focus (an app's `returnFocus`, else a stage's canvas); a breadcrumb keeps the focus on
  a pressed step; a form's text field: Escape puts back what was there before typing (a second Escape goes on); the
  selection bar's actions drop their words before its count is cut; a Shift press on a tree or list row selects no
  text.
- Struct\* viewer: Escape in a search field with text clears the text only; the next Escape ends the tool.
- `Legend` can act on its entries: an eye per entry (`shown`, `toggle`), a selected entry (`selected`, `select`), a menu
  per entry (`menu`) and a `header`, with one Tab stop and arrows; two glyphs, `outline` and `hatched`; an acting legend
  is bounded in width (`--msui-legend-min`, `--msui-legend-max`) and scrolls past its slot's height. A legend with none
  of them draws as before.
- Cut text shows its whole text on hover only while cut, everywhere: rows (label and description joined with " · "),
  a toolbar's captions, a selection bar's words; never over a native title, never twice. `Button`, `OverlayButton` and
  `ActionToolbar` items pass `data-*` attributes; `Meter`; a toolbar button's badge sits on its icon, clear of its
  caption; `StepCard`'s `textSize`.
- `GroupedList` (`components/list/grouped-list`): groups that fold under their heads (a label, a count), rows that open
  a body in place (one at a time, or `openMany`), the selection grammar, virtualized with sticky heads and the tree's
  keys; `listWindow` takes row offsets for rows of different heights.
- Timeline rows: a lane's name shows whole on hover while cut; positions, shown and said, go through an app `format`
  (default the number with its unit: "0.4 s / 2.0 s"); with no clock a row shows one line instead of dead controls, and
  its clock may be a state; the position and status shrink instead of overflowing, and a counted row's speed becomes
  its chevron at the narrowest width.
- `Segmented`: a strip narrower than its segments becomes a `Select` of the same options (loaded when first needed),
  its label above it; `SegmentedStrip` is the strip with no fallback; `segmentedFits` takes an optional container
  width. Every params control is named by its row's label (pinned by a test).
- `cascadeShown`, a tree's cascading eye: a parent reads hidden when anything under it is, and one press shows or hides
  all of it in one call. A tree row's keyboard focus lands in one frame write, and a cut row shows its whole text on
  arrow focus. `pnpm -C packages/ui test:browser`: a by-hand Chromium tier.
- `Kept` (`@molstar/ui/dom`): a part built the first time it shows, then shown and hidden, paused while hidden, the
  focus placed when it hides; the shell's frames keep their view's body in it (a group folded to its header builds its
  body when first unfolded; the focus stays on the fold button as it folds). `ShellModel.markChanged(ref)`: a dot on a
  view's rail button, tab or folded button while it changed out of sight, read in its name, cleared when it shows.
- Struct\*: a representation switched to another type (the inspector's strip, its form, `representation.update`) takes
  the new type's own size theme where the old type's default stood (a spacefill's physical, a cartoon's uniform), as
  Show as draws it; a size theme chosen on purpose stays.
- A hidden legend entry reads muted; `GroupedList`'s chevron turns by its own row; a narrow `Segmented` strip stays
  inside its box while its select loads; a tree keeps the focus on rows a fold moves back; `ToolbarItem.captionWhole`
  keeps a caption whole, wrapping in a narrow slot. Struct\*: the unknown-hosts prompt's Allow once caption is never cut.
- Struct\*: the inspector's quick section shows a type's rows as it has them after a type picked before it loaded, so an
  undo back to it no longer changes them; the hosts prompt's Allow once is named by its caption once.
- Shift+↑↓ in a grouped list extends the selection (`ListSelection.extendFrom`). A toolbar or rail button with a caption,
  and a select's button, are named with the words they show; a caption that shows a key is announced as the button's
  keyboard shortcut (`aria-keyshortcuts`), not in its name. Folding a column into the rail or to its edge moves the focus
  to the button that brings it back. The playback bar's disabled controls give their reason and look disabled.
- Playback: the step position buttons are named with the position they show first (e.g. "1 / 20, Steps: Intro"), so
  voice control and screen readers match what is seen (WCAG 2.5.3); the views' accessibility tests check that every
  control's name holds its visible words.
- Lists: Shift+↑↓ ranges the selection in `Tree`, `VirtualList` and a multi `OptionList`, as in the grouped list; a
  `VirtualList` with a selection is a listbox with one Tab stop (Tab lands on the last selected row) and moves its focus
  with ↑↓, Home and End; a key another handler took is left alone; a change of the selection from outside the list
  forgets its anchor; Shift+↓ in a select's search field is the field's; a tap focuses the row tapped.
- Struct\*: the page canvas draws the built-in effects and passes again (occlusion, shadow, outline, bloom, glow light,
  depth of field, tone mapping, antialiasing, illumination, multi-sampling); Canvas settings hide what the canvas does
  not compose and disable what the device cannot draw, with why; the effects' order is part of the look
  (`canvas.set { look: { effectOrder } }`, a map of numbers by effect id, replaced whole); the display range says what
  is in effect; a look keeps an effect the device cannot draw.
- Struct\*: a parent row's eye in Scene reads shown only while everything under it is shown, and a press shows or hides
  all of it in one undo step (a particle list's cell box left as it is; an empty Components group has no eye); History,
  Snapshots and State tree get the changed mark when something changes out of sight; Molecular Surface's quick Size
  appears only while its wireframe draws.
- Struct\*: Settings › Canvas names the effect order's rows by their effects and its headings in sentence case (Glow
  light, Tone mapping, Field of view); a parent eye in Scene says what was pressed in the status line ("Shown the
  components of '1CBS'", "Hidden 'Ligand'").
- Struct\*: a bad paste says the data could not be read as its format, with the reason behind Show; Scene's eyes are
  Hide or Show toggles whose names stay unique across structures; Illumination's rows, its budget and pace too, are
  disabled with a reason while it is off; an empty Snapshots tab has one Add.
- Lists: a press, with Shift or Mod too, moves the focus to the row pressed; a focused row's ring is drawn whole. The
  rail's Tab stop is the selected view. The playback steps' list: the arrows go from its filter into the steps, one
  Tab stop at the current step, which shows when it opens.
- Video export: an MP4 is H.264 unless another codec is chosen; an odd side or a size past the browser's H.264 no
  longer writes VP8, which QuickTime Player cannot play. Past the browser's H.264, an H.264 WASM encoder composed as the
  opt-in fallback (`videoExport({ fallback })`; none by default) renders it (up to 4096 × 2304 at its level's rate), Quality mapped to its quantization and what it cannot use said. The saved file
  sits on the footer's row with Save again and its clear button (`ActionFooter`'s `dismiss` and `secondary.shown`).
- `PD.Group` can name the boolean that switches it on and off (`switchedBy`); graphics' illumination params use it.
  `@molstar/ui`'s params form draws such a group as one switch row, its other params behind the sliders button and
  none while off. Struct\*'s Lighting and effects shows Illumination as one row like Fog, without a "Turn on
  Illumination" reason under each row. The classic UI is unchanged.
- Menus: a toolbar's menus use the context menu's level and look: their submenus stay open while the pointer moves
  diagonally toward them (menu aim, by the flyout's four corners) and open on the side with room; → opens a submenu
  and ← goes back in every menu, whatever side it opened on; a submenu closes when what it hangs from moves; a row can
  show a value, a group heading, a key with its check, and a check that follows a state.
- Stage: the bottom row (the status, its notices, the row's slots, the corner's toolbar) stays at the bottom at every
  width; the toolbar no longer moves when a selection bar or a toast appears (an app's scale bar may be covered at a
  narrow stage). Shell: the rail's Hide button and its menu row draw a panel closing toward the rail's side.
- Struct\*: a background chosen in Settings reaches the canvas, and a transparent one shows checkers; what the canvas
  draws is the viewer spec's (`StructViewerSpec.canvas`: effects, passes; the default spec leaves them to the host);
  the effects' order is one row opening a reorder list; Storage lists the theme the page keeps, with Forget.
- Video export: a crop is made even outward (the box drawn is the size encoded); a crop can Expand by frame pixels on
  each side; Auto-crop fits the whole animation (a spin's or a rock's sphere, a story's or a trajectory's frames);
  the region encoded is outlined on the preview, and a pixel an encoder cuts is said on the saved line.
- An app registers its named glyphs (`registerIcons`, `@molstar/ui/icons`; names typed by augmenting `AppIconNames`;
  an unknown name draws `circle-help`) and adds its domain's label words (`addLabelWords`); Struct\*'s molecular
  glyphs, SNFG symbols and structure label words live in Struct\*.
- Struct\*: a Scene tree row is data: an extension's row has no body under it (PAE opens from its row's Open, a
  double-click or the inspector); a click in the Focus section picks the row, Focus again and Frame are in its menu, a
  double-click and the inspector; Show all is a link (`TreeRowView.link`). The PyMOL / VMD console's rail tab sits with
  the views (under More when narrow); the command menu draws the command icon everywhere.
- Video export: the saved line and the footer name both sides when an encoder's even sides cut width and height.
  Struct\*: the effects' order follows an undo at once, even while moves are being sent.
- Lists: Shift+Home and Shift+End select to the list's ends, passing over disabled rows. A select's typed character
  goes into its search. A control showing only a key is named by its action, the key a hint. Every eye has one name
  ("Visibility of X") with its state in `aria-pressed`. Struct\*: a partly hidden parent says "some hidden"; the
  inspector header's eye follows its row.
- One announcer (`announce`, `@molstar/ui/dom`) says what a part does not show, in the open modal if there is one;
  a range made by Shift+Home, Shift+End or Mod+A says how many rows are selected (`said` words, "N selected"); a
  status can be shown without being said (`spoken: false`).
- Struct\*: the selection says where, then how many ("A 23–38, 52–60 · B 7 · 26 residues"; one residue "ALA 23 A (8
  atoms)") in the bar, the Selection panel, the hover and the status line; Clear selection draws a dashed square
  crossed out; v5's selection queries are back in the command menu's Select group, opened by Queries in the
  Selection tab's header.
