# Visual language: `@molstar/ui`'s foundations, applied strictly, and the few rules a viewer adds

Part B of the UX principles; Part A, interaction, is [ux-principles.md](ux-principles.md). The rules are shown as
component patterns (`Struct*/Viewer/Design/Patterns`, each page proving the rules it lists) and every mock is built from
them and reviewed against their checklist.

## Intent

How every view of the Struct\* viewer looks, as rules a lane follows and a reviewer checks by looking: when a control
has a label, how far apart things sit, what is a title and what is a fold, where the accent goes, which control a param
gets, what a row looks like picked, what is rounded. The author, after playing the first mocks: "we should have a
consistent and nice visual language", "unstyled textbox ... should be careful about these. similar with other controls",
"careful about the "rounded border with things"", "i wonder if we need a "label" everywhere for example. and missing
spacing etc."

The rules sit on `@molstar/ui`'s foundations (`packages/ui/core/src/styles/_spec/README.md`, cited "foundations section n" below)
and never contradict them; what the viewer needs and the foundations lack is proposed as a foundations addition (the
last section), built there, never as a local style. They are the default UI's (`@molstar/struct-viewer`); a host's own
UI may look as it likes and still gets the behavior (Part A).

## Precedents

- **`@molstar/ui`'s foundations and shell** (foundations section 1 to section 8): taken whole: tokens, the 4 px grid, type scale, rows
  24 and controls 20, one inset, one label column, the trailing column, radii by role, elevation only for what floats,
  view padding and text column, section rhythm, the view primitives.
- **Inspector panels of design tools** (Figma, Blender's properties): taken: identity first, then the few settings
  touched most, then everything else folded; controls whose content names them carry no label. Not taken: labels on
  every row, boxed property groups.
- **An earlier viewer the author showed** (2026-11-24: "this is what [it] did for the params. i like this better, but
  adapted to our new UI"; "the more compact toolbar was nice too"; "the export animation tab etc"; "and missing
  auto-crop"): taken: the inspector's quick section (a caption naming the value over each strip, the sliders touched
  most) over the regular form (a select per choice with its params button); one compact floating toolbar pill with
  hairlines between groups and corner marks on buttons with menus; the export card's Image | Animation tabs over a
  preview of the frame with Auto-crop. Not taken: its own sizes and colors (ours are the foundations').
- **The batch 1 mocks** (what went wrong, the author's screenshot of the Scene inspector): a title "Cartoon" over a
  Spacefill; a label on every row ("Show as" beside icons, "Color" beside painted swatches); the type strip touching the
  swatches; uneven gaps; a heavy accent box around the picked swatch; a fold heading in the accent color; "(3 at
  default)". Each rule below names the one it fixes.

## Decision

**A remark becomes a rule**: each correction the author makes on a mock is written here (or in ux-principles.md) in the
same change, and into the alignment sweep or the patterns' checklist when it can be measured (the toolbar's gap, the
text and trailing columns, hover-only actions). Why: the same looks recurred until written down.

Each rule: the rule, why, then **Do** and **Don't**.

### B1. Labels: only where the content does not say what it is

- **A control gets a label when its value alone does not name it**: a number, a select of plain words, a toggle's state,
  a text field. **It gets none when its content does**: a color swatch with its value, a toggle or check with its own
  text, a button. Why: a label beside a self-describing control is noise that pushes the control off the value column
  and doubles the reading; the screenshot's "Show as" and "Color" said what the icons and swatches already showed.
- **A strip of shortcuts gets a caption that names its value**, above it, on the text column: the name muted, the
  current value strong ("Type **Cartoon**", "Color **Chain ID**"). Its icons and swatches carry no label of their own
  (each has its tooltip). Why: the caption says something the strip cannot (which one is picked, in words, also when the
  current value has no shortcut), so it is not the noise above; a label beside the strip only repeated it.
- **A strip of words gets no caption**: its picked segment already says the value in words, and its title or section
  says what it chooses ("Color, transparency, glow" over Color | Transparency | Glow | Material, never "Change
  **Color**" above it: the author, "twice "color""). If the strip needs a name its section does not give, the name
  alone, without the value; the value in words only when it has no segment.
- **A group heading names several** (a section, a fold, a `ViewHeading`): its controls do not repeat it ("Lighting" →
  "Ambient", "Key", never "Lighting ambient").
- **Never a label repeating the title or the section** ("Opacity" under a section called Opacity).
- **A header's kind names only what the title does not** ("Representation" under "Polymer", "Volume" under a map's
  name): never a scope or a category its place already says ("Preferences" on Settings, "In the session" on Canvas
  settings), a count or state the body or the row above shows ("2 of 8" over a numbered list, the row's own
  description, the selection's summary), nor a word marking the mock ("Stage pane"). Why: the author, "in general we
  should not show duplicate/unnecessary information like this".
- **Labels sit in the form's label column** (foundations section 5: `--msui-label`, one width per form, never wrapping, cut
  with a tooltip past the cap). An unlabelled control spans from the label column's start to the trailing column (the
  full width), so a strip of icons or swatches reads as its own row, not as a value of the row above.
- **Units and formats**: the unit after the number in its own column (foundations section 5, numbers by place), figures
  tabular, thousands separated ("3,624 atoms"), the precision the value needs ("1.5 σ", "0.78 Å", "1.00" only where two
  places mean something). Opacity is shown as a percent ("100 %", the form's unit) and kept 0 to 1 in the model and the
  commands (`viewerSpec.units.opacity`).

Do:

```
│ Type  Cartoon                       (caption: name muted, value strong)         │
│ ▣ ▢ ▢ ▢ ▢           (icons: tooltips Cartoon, Ball & stick, Spacefill, …)      │
│ Color  Chain ID                                                                  │
│ ▓▓ ▓▓ ▓▓ ▓▓ ◙       (the picked one ringed; Uniform dotted)                       │
│ Opacity    ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━●       100 %      │
│ Type       Cartoon                                              ▾   ⚙           │
```

Don't: `Show as  ▢ ▢ ▣ ▢` / `Color  ▓▓▓ ▓▓▓ …` / `Value  ◼ 154, 163, 173` (a label beside each strip saying what it
shows, "Value" saying nothing; the icons the only way to the type).

### B2. Spacing and rhythm: the grid, and nothing touching

- **Everything on the 4 px grid** (foundations section 3); the steps used in a panel: 4 (a control inside its row, a surface's
  pad), 8 (between top-level blocks, foundations section 8.3), 12 (the inset), 16 and 24 (around empty states and the
  inspector's identity).
- **Rows stack at the row height** (24, foundations section 4) with the control centred (20), so stacked controls keep a 4 px
  gap by construction; a taller control is a whole number of units: the type strip 40 (`Segmented` `lg`: 32 px segments
  in a well a surface pad around them), the swatch strip 32 (24 px tiles and a unit above and below, so a picked tile's
  ring never touches the rows around it), a caption 16 a unit above its strip.
- **Tiles are two units apart** (8, in both directions when they wrap): a picked tile's ring reaches a unit outside it
  (2 px offset and 2 px ring), so a unit stays clear between a ring and its neighbour. Swatch tiles are 32 × 24.
- **Between groups of controls two units** (8: the body's gap); between a section's header and its first row one unit,
  at its bottom two (foundations section 8.3); a fold's open body indents one form level (12, foundations section 5) and keeps the
  same rhythm inside.
- **Panel edges**: the view's padding and text column (foundations section 8.2: 6 + 8 = 14); trailing controls end on the
  trailing column (18 from the right edge). A view never adds its own padding.
- **What sits on one line**: a control and its unit, a value and its trailing action, an icon strip alone, a swatch
  strip and the picked theme's name. Never two independent controls on one line except a pair the param defines (a
  range's two ends, a vector's three numbers).
- **Nothing touches**: a strip, a field, a slider and the next row are at least a unit apart; tiles two units apart;
  nothing sits on a hairline.
- **A fold keeps its place**: nothing above or below a fold moves when it opens, except what the fold pushes down; its
  header stays where it was. Why: the author ("its weird the spacefill options header moves when expanded"); a header
  that jumps loses the pointer and the eye. `@molstar/ui` holds it (only the outermost `ViewStack` fills the body; a
  stack inside takes its content's height, foundations section 8.3).

Do: a caption, a unit, its strip; two units to the next caption; two units to the sliders. Don't: the screenshot's type
strip whose tiles touch the swatches, rows 12 and 20 apart in one form.

### B3. Hierarchy: identity, then quick settings, then details

- **A title says what the thing is now, and each value shows once.** It is derived from the model, never a label kept
  from an earlier state: a representation's inspector is titled by the node it is for, its component ("Polymer"), its
  kind muted on the header's right ("Representation") before the eye; the current type and theme are named by their
  captions ("Type **Cartoon**"), not again in the title. Why: the screenshot's "Cartoon" over a Spacefill, and the
  author on the revision: "the cartoon being there twice looks weird".
- **One title per view** (md, strong, one line, cut where it is long: foundations section 8.3); the subtitle xs or sm muted, one
  line. Headings inside a view are section headers (a well's header) or `ViewHeading` (xs strong muted).
- **Folds are neutral**: a fold's heading is regular text in the text color with its chevron on the trailing column;
  never the accent, never strong bold beyond the section weight `@molstar/ui` gives it. Its **meta is muted and terse:
  what changed, not what did not**: "3 changed" when three params differ from their defaults, nothing when none do. Why:
  "(1 at default)" counted the wrong thing and the accent made a fold look like an action.
- **The inspector's order** (the author's direction, 2026-11-24, from an earlier viewer they showed): identity (the
  component as the title, the kind, the eye); the **quick section**: the type strip under its caption ("Type
  **Cartoon**": the common types, `viewerSpec.inspector.commonTypes`, a full-width strip of equal segments, large icons
  optically centred, the picked one raised), the color swatches under theirs ("Color **Chain ID**": the common themes,
  `viewerSpec.inspector.commonThemes`, a single-color theme dotted, painted in its color, and a press on it opens the
  color picker over the panel to set that color in place: the author, "so it can be adjusted in place"), then the sliders touched most (Opacity, Size) with
  their value and unit on the trailing column; then the **full params as the regular form**: a select per choice listing
  every choice ("Type", "Color theme", "Size theme"), a params button beside each that opens that choice's own params in
  place under its row (the form's mapped param); then contributed sections. Why: there are far more types and themes
  than icons; the strip and swatches are shortcuts to the common ones, never the only way, and the params are where the
  form puts them, not behind a fold of their own with a count. Nothing above the identity.
- **Custom controls used most up, details below: one pattern for every inspector** (the author: "detail maybe we don't
  need to spend space on. and in general, this is just a "pattern", same for the volumes. basically: custom often used
  controls up, detailed below."). The quick section holds only the few controls a person reaches for most, drawn as
  custom controls (a type strip, swatches, a plot, a plane's axis and position); everything else, quality and detail
  included, is a param of the form below. A representation, a volume representation (its slice plane and level up, Type
  and themes below), the Sequence node (style, letters, chains up): the same order. Why: space at the top is for what
  changes often; a strip for a rarely changed setting pushes the form down for nothing.

### B4. Emphasis and color: one accent, used for acting and for the picked thing

- **The accent marks the primary action and the picked item, one at a time per surface** (foundations section 1): the one
  button a footer leads with (Download, Run, Apply), the picked choice in a segmented control or menu, the open tab's
  line. Never a heading, a fold, a label, a hint or a count.
- **A picked swatch, tile or choice shows the component's own picked state**: a segmented control's raised segment, a
  menu's accent text, a swatch's thin ring; never a thick accent box drawn around it. Why: the screenshot's heavy box
  outweighed the swatches it marked.
- **Swatches take the controls' shape** (the author: "consistent borders (squircles) on the swatches"):
  `--msui-radius-md` with the root's `corner-shape` (`--msui-corner-shape`: squircles where the browser draws them), as
  the type strip's segments. **The ring is concentric** (foundations section 6): 2 px of `--msui-focus` 2 px outside the tile,
  its radius the tile's plus its offset (an outline follows the tile's radius and shape), built as
  `--msui-picked-ring`.
- **Data colors only in data**: chain and theme colors, swatches, legends, a plot's scale. The UI around them is tokens;
  data colors keep their values in dark (themes.md); a swatch on a surface of nearly its color gets the foundations'
  edge (`--msui-edge`).
- **Danger only for what destroys** (a Remove in a menu, an error line); success and warning only in the status and
  results.

### B5. Controls: `@molstar/ui`'s, the one that fits the param

- **Only `@molstar/ui`'s controls**, never a raw HTML input, select, checkbox or button, never a control restyled in
  place. A control the viewer needs and `@molstar/ui` lacks is a foundations or components addition.
- **Which control for which param**:

| Param                                                                         | Control                                                                                                                                                          |
| ----------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| a choice among many with a few common ones (a representation's type, a theme) | the regular select listing every choice, a params button beside it when the choice has params; the common ones as a strip of shortcuts in the quick section (B3) |
| a strip of primary choices with icons (the common types)                      | `Segmented` `lg`, icon only with tooltips, under a caption naming its value (B1)                                                                                 |
| 2–4 choices with icons (a mode, a side)                                       | `Segmented`, icon only with tooltips                                                                                                                             |
| 2–6 short words                                                               | `Segmented` with text; past its width an even grid (B12, L3)                                                                                                    |
| 7 or more choices, or a name longer than two words                            | `Select`                                                                                                                                                         |
| the common themes (painted choices)                                           | a swatch strip (`Swatches`) under a caption naming its value                                                                                                     |
| a color                                                                       | a swatch with its value opening `ColorPicker`                                                                                                                    |
| a number in a range                                                           | slider and number (`ParamsForm`'s numeric), the unit after it                                                                                                    |
| a number without a range                                                      | `NumberInput` with its unit                                                                                                                                      |
| on/off                                                                        | the form's switch, labelled; a check where it sits in a list                                                                                                     |
| text, a name                                                                  | `TextInput`                                                                                                                                                      |
| a target, a query                                                             | the target field (commands.md)                                                                                                                                   |
| a group, a mapped union, a list                                               | the complete params form's folds and rows (packages.md, the params form)                                                                                         |

- **Sizes**: controls 20 in a 24 row (foundations section 4), a strip of primary choices 32 segments in a 40 well, swatch tiles
  32 × 24, toolbar buttons 32, touch 44 (`viewerSpec.targets.minPx`).
- **Disabled says why**: greyed with its reason in the tooltip, never hidden when it is the expected action, never
  enabled to fail.

### B6. Rows and lists

- **Anatomy** (foundations section 8.5, `ViewRow`): the icon slot (kept when empty), the label, a muted facts part on the same
  line, trailing actions (the eye, the menu) on the trailing column; one line; the label keeps its width first, then the
  facts fade (foundations section 2). A second line only for a row kind whose design asks for it (none in the default UI's
  lists).
- **States are `@molstar/ui`'s**: hover the control hover step, picked the selected state (`aria-selected`), keyboard
  focus the focus ring. **No accent edge, no rounded box drawn around a row, no second highlight** (the author: "careful
  about the "rounded border with things"").
- **Truncation after a whole word, then "…"** (foundations section 10), the whole text in the side tooltip (foundations section 8.5); the UI's own labels never cut.
- **Counts and Show all** are rows like the others (muted label), never buttons in a box.
- **Actions on hover; states always** (foundations section 8.5; the author: "controls should appear only on hover, except when
  they indicate state (e.g. hidden representation)"): a row's buttons (the eye, a retake, "…") show on its hover or
  keyboard focus, their place kept so nothing moves; a button that says the row's state (`rowState`: the eye of a hidden
  node) and a mark that is not a button (its own look, a spinner, a color dot) always show.

- **A list that can be reordered is dragged** (the author, 2026-11-26, at Measure's picks with only up and down
  arrows: "should obviously get drag and drop reorder"): every reorderable list (a target's style layers, Measure's
  picks, snapshots) is `@molstar/ui`'s one pattern: `reorderRows` on the list, a grip (`ReorderGrip`, `data-grip`) on
  each row shown on hover and focus, the drop line where it lands, and the grip's ArrowUp and ArrowDown as the
  keyboard's path; never arrow buttons as the only control. Why: a list's order is set by moving its rows, as anywhere
  else; buttons per row double the row's actions and move a row one place a press.

- **A row is a thing; an action is a button** (the author, on "Clear the session" drawn as a row with a muted
  description: "the action and description are almost same font, no separator"): an action has a verb on a button
  (its icon beside it), its explanation in the tooltip, never a muted run-on after it; a row with a description is an
  object and its facts. A destructive action is the quiet button last in its group, undone by Undo, not asked.
### B7. Surfaces

- **A panel's sections are wells** (the author's direction, 2026-11-24, from a reference: a "Geometry" section as a
  rounded well, its header, a form row, a footer row inside it with Reset on the left and Download, the accent, on the
  right): `Expandable`'s default `well` variant, a quiet surface on the panel at the concentric radius
  (`--msui-radius-md`, foundations section 6), its header, its body and an optional footer (its one action) inside it. Sections
  are a unit apart (`ViewStack gap="sections"`). Why: a well groups a section's header, rows and action as one thing
  without a line, and the panel reads as a column of tasks.
- **No ad-hoc box**: no border, shadow or fill a view invents around a section, a form, a strip, a list or a plot, and
  never a box around a single row; groups inside a section are told apart by space first, a hairline only between groups
  of one surface (foundations section 1, section 8.1).
- **Only what floats is elevated** (foundations section 6): menus, popovers, toasts, the selection bar, the hover label, a
  floating stage pane, the command menu take the float shadow and `lg` radius; a well is rounded but never shadowed. The
  panel itself is square to its column.
- **Concentric corners** for anything inside a rounded surface (foundations section 6); a popover covers its column.
- **Scrollbars in the side gutter** (the author: "position the panels so that the scrollbars appear in the "empty
  space""): a scroll viewport ends on its frame's edge, its bar in the view's side padding, never over the content or
  the trailing column; never a scroll inside a scroll (a long list in a section scrolls the panel, a plot or a
  transcript is the one scroll of its view).
- **The canvas's chrome** (the toolbar, status, selection bar) takes its ink from the canvas (foundations: the stage's
  canvas ink) and floats: rounded `lg`, the float shadow. The toolbar is **one compact pill** (the author's direction:
  "the more compact toolbar was nice"): icon buttons, groups told apart by hairlines (`Toolbar` `grouping="separators"`,
  `elevated`), the one place a shadowed pill is right, since it floats over the canvas.

### B8. Icons, type and words

- **One icon set** (`@molstar/ui`'s `Icon`), sized by role and by where it sits (foundations section 4.1): 16 for objects in
  rows, headers and toolbar buttons, 12 in controls and menus, 20 in empty states and in a strip of primary choices (the
  type strip: the author, "the buttons for the repr should use bigger icons"; `Segmented` `lg`, set by its prop, never
  by a local style). A kind has one icon everywhere (a structure, a component, a representation by its type).
- **Type**: the four sizes and two weights (foundations section 2); strong for the title, section headers, a caption's value
  and the primary action only.
- **Words** (Part A, Naming): sentence case everywhere; verbs on buttons ("Download", "Apply", "Make a component");
  nouns on tabs and titles; numbers with units and separators; selections in Mol\* words ("8 residues", "REA 200 | A");
  no implementation words (cell, transform, ref) outside the state tree; hints say what to do ("Drop a file here"), not
  what failed internally.

- **A button names what happens next, in the person's words, never where it happens** (the author, 2026-11-26, on
  Measure's "Measure on the canvas": "i don't know what 'measure on the canvas' is supposed to mean"): "Switch to Select"
  (Measure's "Pick 2 atoms or parts" button became a toggle in its Points header, SELECTION-2: "Pick points on the
  canvas · Esc stops"), never "Measure on the canvas" or "Select on the canvas"; a tool
  that takes the next clicks says in its tooltip how it stops ("· Esc stops"). Why: the place is not the action, and a
  person reads a button as what it will do.

- **Markdown text** (descriptions, the Story card, Help; [markdown.md](markdown.md)): the body at the panel's text size
  and line height, headings a step or two above it (never above the card's title), paragraphs and lists on the 4 px
  grid; a command link in the text color with a dotted accent underline, a web link with a trailing external icon, an
  inert or blocked link muted without underline (its reason in its tooltip); tables scroll sideways inside the text;
  code in the mono token on the sunken surface; images at most the text's width and `viewerSpec.markdown.maxImageHeight`
  tall; the text scrolls inside the card, the card's head and footer stay.

### B9. Empty, loading and error

- **Empty** (foundations section 8.4, `ViewEmpty`): one muted line saying what goes here and how, with its action, at the
  inset, never centred in a void; the canvas's empty state is the glass mark (Part A, 1).
- **Loading**: a skeleton in place after the foundations' delay, never a spinner without words; work past the task delay
  is a task with its label and Cancel (Part A, 6).
- **Error: a command's failure goes to the status line** (the author, on Home's "No entry 9XYZ in PDB." under its form: "the errors should appear in the notification area consistently instead", then "also move errors to the notification area"): a load, a stream, an export, any action that ran and
  failed is posted to the stage's status line (`StatusModel.post(text, 'error', { detail: hint, actions })`), its hint
  muted after it and its actions (Retry, Show) as buttons, staying until dismissed (errors never fade). It never shows
  inline in a form or a panel, and the form never changes height. Why: one place for every failure, wherever the person
  is, and the controls stay where the next press lands.
- **What stays in place**: a check on what is being typed before anything runs (an id in the wrong shape, an empty
  field, a key already used: at the field, the params form's field error: `aria-invalid` and one line under the field,
  added to `@molstar/ui` before slice 1), and a failure that is
  the lasting state of a thing (a failed cell in the State tree, a failed density stream on its row: a mark on the row
  and its facts; its message also posted once, when it happens).
- **A finished action is a toast** (the author: "should things like the "copy" notification be toasts"): what a
  Copy, a Download, a Render or a save did, needing nothing more, is said in the stage's status line (`@molstar/ui`'s
  `StatusModel.post`: it fades, is logged and spoken), never a row in the card. In place stays only what the person
  must act on there: the picture to copy by hand when the clipboard is blocked; a failure is an error in the status
  line (above).
- **A state never moves the controls** (the author, on a switch that pushed the form down: "moving the ui on the switch
  ... yuck"): a transient state (settling, busy, stale, saved) is shown in place, on the thing it is about (a mark on
  the preview, the control's own busy state, the footer's info line), never as a row inserted above the controls; a
  problem a choice causes goes after the options it follows from. Why: the next press lands where the last one did.

### B10. Density and width

- **One density per layout**: desktop rows 24 in panels (foundations section 4); compact (below
  `viewerSpec.layout.compactBelowPx`) the sheet's touch rows (`viewerSpec.density.rowPx`) and 44 targets. Never a third
  density, never text scaled to fit.
- **The narrowest width a view supports** (foundations section 8.4: 180 docked, 240 a window) keeps every rule: the label
  column takes at most 40% of the form and fades (foundations section 5), strips wrap by whole tiles, a strip of primary
  choices steps down to `Segmented` `md` where its `lg` segments do not fit (five at 180), a caption stays over its
  strip (no wrapping of the strip's place), words that do not fit as segments are `Choices`, the header's kind word goes
  before the title is cut, nothing overflows. **The narrow form** (`@molstar/ui`'s, built: the author, "the density:
  broken already"): below about 120 px of value column a slider drops its track and keeps its number, and the form puts
  each label over its value, so at 180 a select with its params button has the full width.

### B11. Dark and contrast

- **Every view in light, dark and contrast from the tokens alone**; nothing hard-coded but data colors. A swatch keeps
  its color; a thin edge separates it from a surface of its tone. Mocks and views are played in both themes.

### B12. Layout: rules measured in a laid out page

The author, 2026-11-26, at the Selection panel: "broken UI on all (paddings, overflows, ...)", "seems like we need
better rules for these in general". jsdom lays nothing out, so these are measured in Chrome over every story at 1280
and 390 px, light and dark, each fold opened in turn (`packages/struct/viewer/_layout/check.mjs`; each rule a fixture
it catches and one it passes). The rule names are the check's.

- **L1. One inset** (`inset`): a card's header, body, strips, swatches, forms and footer start on one left edge, the
  header's text column; a block whose content ends on the trailing column (a footer's actions) may start past it,
  never before. A section's body pads its blocks as a view's does: a strip, a field, a list, an empty line. Why:
  "bodies flush to a card's edge under padded headers"; one edge reads as one thing.
- **L2. Shared columns** (`columns`): a section's labelled rows share one label column and one value column (the
  form's subgrid, foundations section 5; several forms in one section are a `FormGroup`); a narrow form, its labels
  over its values, is its own. Why: "forms indented apart from their labels".
- **L3. A strip that does not fit is an even grid** (`strip-uneven`): every segment one width, the widest one's
  content (measured, `evenColumns`), as many on a line as fit and sharing its width; wrapped, its lines on the same
  columns, the last line left on them, never stretched, never one segment centred alone. 7 or more choices, or a name
  longer than two words, is a `Select` (B5). Decided over a select at a count: the even grid keeps every
  choice one press away at the widths a panel has, and the shape is deliberate at any count. Why: Measure's "Plane"
  alone and centred on a second line, Show as's "Molecular surfa…" cut.
- **L4. Text** (`label-cut`, `clipped-text`, `cut-without-full-text`, `text-spill`): a control's own label (a button,
  a segment, a tab, a choice) never shrinks below its words; variable text (a name, a description, a row's facts) that
  does not fit is cut on purpose, after a whole word (foundations section 10), its whole text in its tooltip
  (`data-tip-overflow`, a title); text never paints past its box. Why: "Molecular surfa…", "Ga…"; a menu row's
  description painted over its label.
- **L5. Nothing past its container** (`past-container`, `h-scroll`, `page-overflow`): no box past the nearest
  surface or clipping box around it; no panel, card, menu or stage overlay scrolls sideways (a table or code in text,
  a sequence, marked `data-scroll-x`, may); the page never scrolls sideways. Why: a cut box hides content, and a sideways scroll in a column is never
  found.
- **L6. Siblings in a row never overlap** (`overlap`). Why: a label under a value reads as neither.
- **L7. Targets** (`small-target`): a press target is at least a line of text (16 px) either way at every width
  (a fold's label, a switch, a legend's title); a control's box is 20 (B5). At phone width the compact density's 44 px
  rows (B10) are the sheet's, not yet built: an open item. Why: a smaller target is missed, more so by a finger; 16,
  not 20, since the inline targets of a form (a fold's label, a switch, help's toggle) are a text line high by design.

## Defaults

Worked examples, the way every view is reviewed.

**The inspector** (the author's screenshot, redone to the pattern the author chose; a component's representation,
Cartoon colored by Chain ID):

```
┌──────────────────────────────────────────────┐
│ Polymer                    Representation  👁 │  B3: the title names the node; its kind muted; the eye
│ Type  Cartoon                                 │  B1: a caption names the value (muted name, strong value)
│ [ ▣  |  ▢  |  ▢  |  ▢  |  ▢ ]                 │  B5/B8: the common types, full width, equal segments, 20 px icons
│ Color  Chain ID                               │  B2: two units between caption groups, a unit to its strip
│ ▓▓  ▓▓  ▓▓  ▓▓  ◙                             │  B4: squircle tiles, the picked one ringed concentrically
│ Opacity   ━━━━━━━━━━━━━━━━━━━━━●      100 %   │  the sliders touched most, value and unit on the trailing column
│ Size      ━━━━━━━━●━━━━━━━━━━━━━     1.00 ×   │
│ Type          Cartoon            ▾   ⚙        │  B3: the full form: a select of every choice, its params button
│ Color theme   Chain ID           ▾   ⚙        │      opens that choice's params in place under its row
│ Size theme    Uniform            ▾   ⚙        │
└──────────────────────────────────────────────┘
```

**The canvas toolbar** (B7, B8; views.md, Stage chrome), with the picking level's menu open:

```
                                    ┌──────────────────────┐
                                    │ ∘ Atom                │  the levels with their icons,
                                    │ ⬡ Residue          ✓ │  the current one in the picked state
                                    │ ⌇ Chain               │
                                    │ … Entity, Model,      │
                                    │   Operator, Structure │
                                    │ All instances         │  a muted group heading
                                    │   Atom, Residue, Chain│
                                    └──────────────────────┘
                  ╭─────────────────────────────────────────╮
                  │ ⟲  ⬡◢ │ ⌖◢  ⤢◢ │ ☼ │ …◢               │  one pill, 32 px buttons, hairlines between groups;
                  ╰─────────────────────────────────────────╯  ◢: a menu (press runs, hold or the mark opens it)
```

**A scene row** (B6):

```
│ ⬡  1CBS  3,624 atoms · 2 chains · Assembly 1              👁  …  │  icon slot · label · muted facts (cut)  · trailing column
│ ⬡  1CBS  3,624 atoms · …                                   👁  …  │  picked: @molstar/ui's selected row, nothing else
```

**The selection summary with its action sections** (B3, B7; views.md, Selection):

```
│ 8 residues · 64 atoms                                   ⌖  …  │  title: the selection in Mol* words; Focus, menu
│ 1CBS  A 12–19                                                  │  muted, one line per structure
│                                                                │
│ Color, transparency, glow                              ›       │  wells, their headers neutral
│ Show as                                                ›       │
│ Make a component                                       ›       │
│ Measure and label                                      ›       │
│ Clipping                                               ›       │
│ Superpose                                              ›       │
```

An open action section: its controls by B1 and B5, its one action (Apply) in the footer, the only accent in the panel.

**The export card** (views.md, Export), Auto-crop on:

```
│ Export                                                   ✕   │
│ Image & animation                                            │  a small heading, then the tabs at full width
│ [ ▣ Image          |          ▶ Animation ]                  │  B5: Segmented, icon and word
│ ┌──────────────────────────────────────────────┐            │
│ │          ┌ ─ ─ ─ ─ ─ ─ ┐          Auto-crop   │            │  the frame previewed in the card; the dashed box
│ │          ╎  structure   ╎                     │            │  fitted to the content once settled; the chip on
│ │          └ ─ ─ ─ ─ ─ ─ ┘                      │            │  (a drag of the box: manual, the chip off)
│ └──────────────────────────────────────────────┘            │
│ Resolution   Viewport                                 ▾      │  selects for many choices (B5)
│ Format       PNG                                      ▾      │
│ Transparent                                          ( )     │
│ Axes                                                 ( )     │
│ Camera                                                ›      │  a neutral fold
│ ───────────────────────────────────────────────────────────  │
│ 867 × 1,290 px · PNG                       Copy   Download   │  the cropped size, muted; Download the one accent
```

**Mock**: none of its own; every mock and view is checked against the Visual checks below. **Precedent**: the inspector
panels above.

### Visual checks

The gate plays every mock and view against these, light and dark, desktop and compact; each is checkable by looking:

1. Every control is a `@molstar/ui` control; no raw input, select, check or button; no control restyled in place.
2. A label only where the control's content does not name it; no label repeats its title or section.
3. Rows at the row height; strips a whole number of rows; nothing touches; groups two units apart.
4. Text on the view's text column; labels on one column; values on one column; trailing actions on one column; every
   block (a strip, a caption, a plot, a form in a popover or the command menu) starts on its container's column:
   mechanically by the alignment sweep (`../tools/align-sweep.js`), an empty list.
5. Titles say what the thing is now; one title per view; folds neutral with terse muted meta ("3 changed" or none); a
   fold's header stays put when it opens.
6. The accent only on the primary action and the picked item, one per surface; picked swatches by a thin concentric
   ring; swatches and segments share the controls' shape (squircles where drawn). 6a. A strip of shortcuts sits under a
   caption naming its value, and its full choice is a select in the form.
7. A picked row is `@molstar/ui`'s selected row: no accent edge, no rounded box.
8. Sections are wells (`Expandable`'s default); no ad-hoc box, none around a single row; only floating things shadowed.
9. Icons from the one set at their role's size; sentence case; verbs on buttons; numbers with units and separators.
10. Empty, loading and error look as B9 says; long text is cut; nothing overflows at the narrowest width (B12, the
    layout check: an empty list); toggling any
    control moves nothing above or beside it (press every switch and select and watch the rows).
11. Dark and contrast from the tokens; data colors unchanged.
12. Every scroll viewport ends on its frame's edge, its bar in the side gutter; no scroll inside a scroll.

### The lint-able subset

What a mock lane and, later, a lint rule check mechanically in `packages/struct/viewer/src` and the mocks:

- no `<input`, `<select`, `<textarea`, `<button` in JSX (use the components);
- no inline `style` setting `border`, `border-radius`, `background`, `box-shadow`, `outline`, `padding`, `margin`,
  `font` or `color` on a control or row (a layout `display`, `gap` from a token, `width` of a fixed region are allowed);
- no `--msui-accent` in a view's or mock's own style (the components apply it);
- no hard-coded color outside data (a hex or rgb in a style that is not a data color).

## Configuration

Every size, gap, radius and color is a foundations token, restyled by tokens; the viewer-level items it reads are Part
A's (`viewerSpec.density.rowPx`, `viewerSpec.targets.minPx`, `viewerSpec.layout.compactBelowPx`).

| Item                                           | Default                                                                | Why                                                                  | Alternatives                 |
| ---------------------------------------------- | ---------------------------------------------------------------------- | -------------------------------------------------------------------- | ---------------------------- |
| `viewerSpec.theme` (Part A)                    | `auto`                                                                 | follows the person                                                   | `light`, `dark`, `contrast`  |
| `viewerSpec.inspector.commonTypes` (views.md)  | cartoon, ball & stick, spacefill, molecular surface, putty             | the type strip's shortcuts; every type stays in the Type select      | any list; empty: no strip    |
| `viewerSpec.inspector.commonThemes` (views.md) | chain ID, element symbol, secondary structure, hydrophobicity, uniform | the swatches' shortcuts; every theme stays in the Color theme select | any list; empty: no swatches |
| `viewerSpec.units.opacity`                     | `percent` ("100 %"; the model keeps 0 to 1)                           | a person reads opacity as a percent                                  | `fraction` ("1.00")          |
| `viewerSpec.markdown.maxImageHeight` (markdown.md) | 320 px                                                             | the text stays readable in a 340 px card                             | any                          |

## Foundations additions (each `@molstar/ui`'s)

Built in `@molstar/ui` (the polish pass), unless marked otherwise; what is still to add is in packages.md's additions
table with its slice:

- **`Segmented` `lg`** (built): 32 px segments with 20 px icons in a 40 px well, for a strip of primary choices (B5, B8;
  foundations section 4.1). Its segments already share the column's width equally (no `fill` option was needed); tabs of an
  icon and a word are `Segmented` with icons and labels.
- **`--msui-picked-ring`** (built, with `--msui-picked-offset`): 2 px of `--msui-focus`, 2 px outside the item, an
  outline so concentric (B4; foundations section 6, picked tiles). Rows and segments keep their own picked looks.
- **`Swatches`** (built, `components/swatches`): tiles 32 × 24 in the controls' shape, two units apart, a single-color
  choice dotted, keyboard as a radio group, tooltips, wrapping by whole tiles (B1, B2, B5).
- **A caption with its value** (built, `components/caption`; `Segmented`'s and `Swatches`' `label`, with `valueLabel`
  for a value outside the strip): muted name, strong value (B1; foundations section 5, captions).
- **A kind word in a view's header** (built, `ShellViewDef.kind`): muted, after the title, before the actions; it
  goes before the title is cut (B3, B10; foundations section 8.3).
- **A slider's unit** (built, `ParamsForm`'s `units` by param name): "100 %", "1.00 ×" after the number (B1, B3).
- **The narrow form** (built): labels over their values under about 120 px of value column, and a slider narrower than
  about 120 px drops its track (B10; `@molstar/ui`'s foundations, section 5); at 180 a select with its params button then has the full width.
- **The picking level as a badge** (built, `Toolbar`'s `badge`) on a toolbar button's corner; a press held or on the
  corner mark opens a button's menu (views.md, Stage chrome).
- **A section's footer inside its well** (built, `Expandable`'s `footer` holding an `ActionFooter`: set defaults, an
  info line, the trailing actions with the primary one in the accent) (B7). The well itself was already `Expandable`'s,
  as Settings uses it.
- **The export preview** (not `@molstar/ui`'s: the viewer's own): the frame, the crop box with its handles and the
  Auto-crop chip are the export view's, not generic enough for `@molstar/ui`; the footer's leading icon is
  `ActionFooter`'s reset.
- **Fold meta** (slice 2): `Expandable`'s `meta` slot drawn muted and terse, and the params form computing "N changed"
  (B3), for the folds that keep one (not the inspector's choices); with it a per-row changed mark and Use default.
- **The params form's field error** (now, before slice 1): `aria-invalid` and a line under the field (B9).
- **`ColorTile`** (built): a Uniform swatch and a level's color tile open `ColorPicker` in a popover over the panel's
  column (B3).
- **Rows** (built: `ViewRow` `size`, `content`, `plain`, actions on hover, `rowState`; a checklist row; drag grips on
  hover in `reorderRows`) (B6).
- **The toast host** (built: `StatusModel.post` with actions, auto-dismiss with its countdown) (B9).
- **Unlabelled blocks** (built): `.msui-block` puts a self-describing block (a strip under its caption, a caption, a
  plot, a preview) on the text column in a view's body or a well, as a form or a row is; nothing pads by hand.

## Rejected alternatives

- **Flat sections** (header rows on the bare panel; the first draft of B7): rejected by the author for wells.
- **A label on every row** (the batch 1 mocks): rejected (B1): it doubles what icons and swatches show and pushes them
  off the value column.
- **The viewer's own look** (a glass style, its own radii): rejected; the foundations are the look, and a host restyles
  by tokens.
- **Counting defaults in fold heads** ("12 at default"): rejected (B3) for "N changed".
- **A representation's params behind folds of their own** ("Spacefill options (3 changed)"; the first revision of this
  draft): rejected by the author for the regular form, a select per choice with its params button (B3).
- **The strip and swatches as the only way to a type or theme**: rejected (B3): far more choices than icons; they are
  shortcuts to the common ones.
- **The export frame drawn only on the canvas**: rejected by the author's reference for a preview in the card with
  Auto-crop; the canvas keeps the outline (views.md, Export).

## Consequences

- Every view in [views.md](views.md) and every mock is drawn and reviewed by these rules; views.md's sketches follow
  them (the inspector, the Scene panel, the command menu's fold).
- The mock rules (`../briefs/mocks-rules.md`) carry the Visual checks and the lint-able subset; the patterns' README
  carries the review checklist (the alignment sweep, the columns, the rhythm, the scrollbar, nothing moving, actions on
  hover).
- packages.md's `@molstar/ui` additions table lists the foundations additions still to add, each with its slice.
- A lint rule for the subset in `@molstar/struct-viewer` (slice 1), so the rules hold after the mocks.

## Tensions

- **Unlabelled controls and screen readers**: an icon strip without a visible label still needs an accessible name: the
  strip's group name comes from the section or an `aria-label`, the icons' names from their tooltips.
- **Terse fold meta** hides how many options exist; the fold's open body shows them, and Help documents them.

## Self-check

The claim: a view built only from `@molstar/ui`'s components and tokens, with these few placement rules, looks right
without local styling. Negated: a view needs a look the components cannot give. The negated world explains the proposed
additions (a picked ring, a swatch strip, a strip height): each is added to `@molstar/ui`, not drawn locally. Built: the
foundations additions marked built above; the mocks are built from the patterns.

## In the specs

| Decision                                                              | Where                                                                    |
| --------------------------------------------------------------------- | ------------------------------------------------------------------------ |
| Labels, spacing, hierarchy, emphasis, controls, rows, surfaces, words | viewer/panels › Visual language                                                 |
| The lint-able subset                                                  | viewer/panels › Visual language › Lint                                          |
| Foundations additions                                                 | design-only: `@molstar/ui`'s foundations spec, decided there          |
