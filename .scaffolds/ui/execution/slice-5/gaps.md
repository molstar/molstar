# Gaps: decided by the loop while the authors were away (2026-12-07, overnight)

The authors: "let's run this as an overnight run all the way towards finalize (dont merge foldback without my approval
and i will also review in the morning)". Each line: what a gate would have asked, what the loop did (as recommended),
where. Nothing here is final until the authors read it.

## Deferred, not decided

- The words design (GATE 1), agreed by the authors 2026-12-07 ("agreed, as recommended"): a public API change no design agreed yet (icons, placeholders, labels leaving
  `@molstar/ui`); drafted (`../../design/domain-words.md`), not agreed; MOVES waits for the authors.
- GATE 2's use by the authors: deferred overnight; the authors' feedback collected and built (stage 3), then accepted
  2026-12-07 ("ok, i think we can accept and finalize this").
- The fold-back: merged by the authors 2026-12-07 ("ok with the foldback").

## The authors' morning feedback (collected; no fixing until it is in)

- The canvas's effects and passes: composable in graphics and the plugin; Struct\*'s page host takes them as options
  (`dom-canvas-host.ts`, every one where undefined), not as a `StructViewerSpec` item. Raised: a spec item (`canvas: {
  effects, passes }`, the full sets by default) so an app can leave some out; a Struct\* design change, not started.
  Decided: as recommended (the spec item).
- Lighting and effects too verbose, on and off: illumination is a `PD.Group` with an `enabled` boolean (not an on/off
  `MappedStatic` as fog and bloom), so the form lays out all its rows flat, off ones each with "Turn on Illumination to
  change this."; the effect order is a slider per effect. Wanted: still composed from canvas3d's params, compact.
  Ideas: a group switched by a boolean drawn as the on/off shape (a switch, its rows behind the sliders button, none
  while off), by an explicit PD hint or a convention; graphics' `isEssential` on the few rows that matter, the rest
  under Advanced; the effect order as one row opening a reorder list; the section one row per effect.
  Decided: an explicit PD hint (a group switched by its boolean), and the reorder list for the effect order.
- Settings' background color does not reach the canvas (reproduced): `canvas.set` marks a person's background by
  `options?.origin === 'person'` (`features/canvas/index.ts`), but a run without an origin is a person's by default
  (`runner.ts`: `options.origin ?? 'person'`), so Settings' edit is not marked, and the theme's shown background
  (`look.behavior.background-follows-ui`, on in the viewer) stays drawn over the look's. Two paths: the look and the
  shown background; the check should read the run's resolved origin.
- "Transparent" shows no change (reproduced): the canvas clears to transparent, but the stage paints the shown
  background behind it (`msui-stage-stage`), and the device's checkered background is off by default (v5's classic
  canvas mounts it on); so the same color shows through. To decide: what transparent shows in the viewer (the checkers
  on by default while transparent, or the stage painting none). Decided: as recommended (the checkers while
  transparent).
- Settings' Storage says "This viewer keeps nothing between visits." (`settings-view.tsx`, the plugin's stores being
  memory), but the app keeps the theme in `localStorage` (`theme.ts`, `ThemeStorageKey`, outside the plugin's stores):
  the line is untrue in the app. Idea: the host tells the viewer what its page keeps, listed in Storage with a way to
  forget it; else the line names what is kept.
  Decided: the theme listed in Storage, with Forget.
- The stage's bottom row jumps: the selection bar, a toast or the status moves the toolbar with it (screenshots: the
  toolbar higher while "Selection cleared" or the selection bar shows, lower without). Cause: ui stage › Overlay
  boxes lifts the whole row (`bottomLift`) when any part would cover the scale bar's box, the corner's toolbar
  included; a wide selection bar or a toast reaching the middle lifts all. The goal was only that nothing covers the
  scale bar. Ideas: the corner pinned at the bottom right (lifted only when it itself would cover a box, a narrow
  stage); the status and the row's slots on their own line, above the scale bar's top whenever one is drawn, so they
  do not move with their width; or each part lifted on its own.
  Decided: the toolbar stays at the bottom right; covering the scale bar sometimes is fine (at a low width the
  toolbar folds anyway). No lift for the status, toasts or the row's slots either: the bottom row's lift over the
  scale bar goes; `reserve` (the middle's width kept clear for the status) stays.
- Submenus lack menu aim in the toolbar's menus (the folded toolbar's "Reset the camera" flyout): `ContextMenu` has it
  (`aimsAt`, context-menu §2, a triangle to the flyout's near corners), but the toolbar's menu levels
  (`components/toolbar/toolbar.tsx`, `MenuLevel`: "hovering another row closes it") are a second implementation
  without it. Wanted: menu aim in every menu with flyouts, by the four-corner area (the pointer and the flyout's four
  corners, so a flyout reaching above or below its row is aimed at too); one implementation shared, not two.
- The video export's saved file looks ugly: "Save again" and a text "✕" as two filled small buttons in a block of
  their own above the footer (`extensions/video-export/src/struct/viewer.ts`, `data-video-saved`), the footer's
  info under them ("Saved 1tqn_spin.webm · 0.9 MB"). Idea: no block of its own; the footer carries it: Save again as
  its `secondary` action (muted text, ui's `ActionFooter`), the clear an icon button (Lucide `x`, ghost, named "Clear
  the file") at the end of the info line, so the saved file is one row.
  Decided: as recommended (the clear kept, an `x` on the footer's row).
- An exported MP4 does not open in macOS QuickTime; v5's did (its H.264 WASM encoder; `backends/h264-wasm.ts` is
  still there). Now `MediabunnyBackend` (origin/master's code, not this branch's): MP4 with H.264 by default
  (`defaultCodec`), WebCodecs' encoder, no codec string unless the person gives one. Not diagnosed: render one in the
  preview and read its boxes (the `avcC` profile and level, the sample entry `avc1`/`avc3`, the `colr` box, `moov`'s
  place, the size's evenness); QuickTime's usual refusals are `avc3` (parameter sets in-band), a High 4:4:4 profile,
  or a fragmented file.
  Diagnosed in the preview (the authors: "our fix"): at up to 4096×2304 the MP4 is H.264 (`avc1`, High, `colr` nclx
  709/sRGB/709 full range) and AVFoundation plays it (sizes 644×654 to 3840×2160, the `colr` variants too). Above
  H.264's limit (4800×2700, 5120×2880) the MP4 holds VP8 (`vp08`): `encoders.ts` takes "H.264, else the first that
  encodes" without saying so, and QuickTime plays no VP8 (nor VP9 or AV1) in MP4. v5's H.264 WASM encoder had no such
  switch. Idea: MP4 stays H.264: past the browser's encoder, the H.264 WASM encoder (`backends/h264-wasm.ts`, still in
  the package), else a refusal naming the largest size; another codec in MP4 only when chosen, its label saying so.
  Decided: as recommended (past the browser's H.264, the H.264 WASM encoder).
  The authors' file (`1tqn_spin (1).mp4`, refused by QuickTime Player): VP8 in MP4 at 596×577. The cause is the
  order in `struct/run.ts`: the codec is probed at the frame's own sides (`encoderFor` at w0×h0), H.264 refuses an odd
  side, VP8 is taken, and the even rounding (`alignmentOf`, EC-394) is asked of the codec already taken (VP8: none).
  Reproduced in the preview (a 596×577 MP4 plans VP8). Fix: round to even before probing H.264 for MP4 (MP4 is H.264
  unless chosen); the size limit above is the second case of the same silent switch. QuickTime Player itself opens
  WebM (AVFoundation does not): AVFoundation's playable is no proof for QuickTime.
  Asked by the authors: the crop snapped to even sides too (the odd side comes from the crop)? Recommended: a video's
  crop box rounded to even sides outward (a pixel more of the frame, never a pixel of the subject cut; inward only at
  the frame's edge), so the box shown is the size encoded.
  Decided: as recommended.
- Auto-crop for an animation (asked by the authors): today an Auto-crop with an animation is the whole frame (EC-396,
  `struct/run.ts`). Ideas: an Expand margin on the crop (images and video), and an Auto-crop that fits the whole
  animation: the scene's bounding sphere as drawn (a spin or a rock about its centre keeps its outline inside it),
  else the union of the drawn boxes over the animation's frames (a story, a trajectory: sampled before rendering).
  Decided: as recommended, both (Expand, and an Auto-crop fitting the animation).
- The scene tree mixes data rows with action rows: PAE's row opens onto "Open the PAE plot" under it (the
  model-archive extension's `compact` body, `SceneOtherRowPart.compact`, viewer spec › Scene › Other rows), beside the
  row's own trailing open button and the inspector's "Open the PAE plot". The authors: an action does not belong in
  the tree as a row; the same for similar features. Idea: a tree row is data (its name, its line, its eye, its
  trailing buttons and menu); actions are those buttons, the menu, Enter or a double-click, and the inspector's
  footer; `compact` goes from the spec (PAE's only user), and an audit of every tree row (Other rows, Extras, the
  lazy stubs' "Loads when opened") for a row or a click that acts.
  Decided: as recommended.
- The rail's hide button (ui's `rail-view.tsx`, "Hide the rail and the views beside it") draws `eye-off`, the icon of a
  thing's visibility everywhere else (the scene's eyes, Hide in the selection bar). Idea: a panel icon by the rail's
  side (Lucide `panel-right-close`, `panel-left-close` where the rail is on the left), as editors draw a side bar's
  hiding.
- The PyMOL / VMD console's rail tab (`terminal`, `dock: 'foot'`, command-language extension) sits at the rail's foot,
  beside History and Settings: asked whether it moves to the top, with the views.
  Decided: as recommended (to the top, with the views).
- The command menu's icon: the rail's corner draws `search` with "⌘K" under it (`core.rail.commands`, `views.tsx`;
  `view.open-commands`' icon in `commands.ts`), Home's footer draws `command` ("⌘"). Wanted: the `command` icon for the
  command menu everywhere (the rail's corner, the command's own icon, Home); the console keeps `terminal`.
  Decided: as recommended.

## Decided as recommended
- ADOPT's marked views (Gate 0 question 5 named the mark, not the views): the log on a warning or error, the snapshots
  on one added from elsewhere, the state tree on a failed cell; never on the person's own change in that view
  (`briefs/adopt.md`).
- PASSES' inventory found Struct\*'s page canvas composing no effects or optional passes since origin/master's merge
  (nothing drawn of occlusion, outline, bloom, antialiasing, …; the headless host draws them): restored in PASSES as an
  app keeping its behaviour (item 1), not asked.
- Deferred to the authors: the screen-effects extension's effects and shader backgrounds in Struct\* (a generic effects
  look section and two app dependencies; origin/master's changelog says Struct\* shows shader backgrounds, not true on
  this branch).
- NAMES' key-caption exception (a control showing only a key it lists in `aria-keyshortcuts`, the rail's "Ctrl+K"):
  kept, as styles § 10 decided before; the alternative a name like "Search commands, Ctrl+K".
- GRAMMAR, a stale anchor: the anchor is forgotten when the selection changes from outside the list (the canvas, a
  command); Shift+↑↓ then starts from the focused row. M2 said only "the anchor kept".
- GRAMMAR: Shift+Home and Shift+End stay moves (M2 names no range to the ends); a question for the authors.
- M2 amended: a held Shift+↑↓ steps a row a repeat; "never a key repeat" scoped to Mod+A and Escape
  (`design/menus-and-selection.md`).
- GRAMMAR: a `VirtualList` with a selection gets one Tab stop (the last selected row, else the first), as M2 says.
- ADOPT, the Scene eyes' cascade: the tree spec's two states (shown, or hidden while any child is hidden), no "mixed";
  the Components group's "remember what I hid" retired (the cascade replaces it); a volume's press cascades to its
  representations; a particle list's press leaves its cell box as it is; the inspector header's eye reads the node's
  own state (a question: should it read the row's?).
- ADOPT, the marks: Snapshots marked on a load from elsewhere, never on the person's own undo; a failed cell marks the
  State tree and (by its log line) History.
- ADOPT's browser case for the mark not built (Struct\* has no browser tier; a config change is a hot file): checked by
  the orchestrator in the preview instead.
- Asked of the authors from the novice pass: Shift+Home/End as moves; a select opening with the focus on its option,
  not its search; "⌘F" and "⌘K" captions named "Search", "Commands" under the key exception; a partly hidden parent's
  eye reading hidden (the tree spec's two states).
- An eye's name and `aria-pressed` both encode its state ("Show X", pressed while hidden), in ui's legend and now in
  Struct\*'s Scene eyes, against WAI-ARIA's toggle practice (a constant name with `aria-pressed`): kept consistent with
  the legend; a question for the authors (both change together).
