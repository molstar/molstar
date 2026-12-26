# Mol\* UI foundations: the specification

`@molstar/ui/styles/foundations.css`: the design tokens (`--msui-*`) and the alignment primitives (`.msui-*`). This spec
is the rules and their reasons; the stylesheet's comments and the foundation stories (`src/_stories/foundations/`,
Storybook › UI › Foundations) cite its sections (`styles §5`).

## 1. Color

- A theme (`data-msui-theme`: `light` (also the default on `:root`), `dark`, `blue`, `contrast`, `auto`) sets the base
  colors only: `--msui-bg`, `--msui-fg`, `--msui-accent`, the states, `--msui-shade` (the direction shades go: black on
  a light base, white on a dark one), the step sizes and the text mixes.
- Everything else is derived where a theme applies (`color-mix` in oklab): surfaces (`sunken`, the surface, `raised`),
  controls (`control` is raised; `hover` and `active` a step each above; `lit` its own step, `--msui-step-lit`, short of
  `hover`), text (`text`, `muted`, `subtle`: below), lines, the muted accent, focus. Why: a subtree with its own theme
  gets consistent shades, and a host restyles by setting a few tokens.
- **A host's tokens go on the element that carries the theme** (`data-msui-theme`; `mountUi` puts it on the one it is
  given, §9.1), in a rule outside the layers: its `--msui-bg`, `--msui-fg` and `--msui-accent` then restyle all of it.
  On an element around it the theme's own base colors win over them; on one inside it the ground and the accent change
  and the surfaces stay. Why: a shade is computed where the theme is set, and inherited as a color.
- **`color-scheme` is the themed element's**, never set on a page's root or a shadow host with no theme: its scrollbars
  and form controls are the page's. A full-page app puts the theme on its root.
- **`auto` is the system's light or dark**, inside an element of another theme too.
- A dark base takes larger steps (`--msui-step-*`): a mix toward white reads as a smaller change than the same mix
  toward black.
- **A well on content's own color** (`--msui-surface-well`: a band of tracks over a canvas, its element's `--msui-bg`
  set to that color): the base under the text at the theme's `--msui-well-mix` (light 8 %, dark and blue 14 %, contrast
  20 %), in sRGB so it reads on any color. Why a token and the larger dark mix: the wells hardly stood apart on a dark
  canvas at light's mix (the author, 2026-12-01: "the contrast on the wells in the dark mode is really bad").
- **Secondary text holds 4.5:1** (WCAG AA) in every theme, computed from the tokens by a test
  (`styles/_test/contrast.test.ts`): `muted` on every fill, `subtle` on every fill but the active one, where it is
  `muted` (a rule that paints the active fill under subtle words sets `--msui-text-subtle: var(--msui-text-muted)`).
  Their mixes (`--msui-mix-*`) are the largest that hold, about. `prefers-contrast: more` takes 0.6 of each. Why a token
  of the theme: a mid-tone base (blue) leaves less room than a dark or a light one. Not held to it: what cannot act now
  (greyed on purpose) and a chevron (no text).
- The accent is for actions and the picked item only; separation is by surface first, hairlines second.
- Contrast: the `contrast` theme and `prefers-contrast: more` keep muted text and lines at their contrast, and give a
  surface an edge (`--msui-surface-edge`): its step from a black base does not show.

### 1.1 Themes in code, and colors for a drawing

- **The list** (`theme.ts`): `ThemeNames`, their `ThemeLabels`, `nextTheme`, light or dark by name (`themeKind`), the
  theme set around an element (`themeOf`) and whether it shows light or dark (`themeKindOf`: the computed
  `color-scheme`, so what is drawn; the name's where no CSS says one). A person's choice is kept by `themeStore(key)`
  (`read`, `write`, `forget`, `follow`): the app gives the key, and which theme shows without a choice. Why nothing in
  it throws: a private browser refuses storage, and a theme is never worth a broken page.
- **Following it** (`watchTheme(el, fn)`; in a scope `onThemeChange`; `watchTokens(el, names, fn)` for a drawing, told
  with its tokens read): one definition of when the colors around an element may have changed: a theme set on it or
  around it, out through shadow roots; a host's own change there: a class; one of the theme's colors, a token the caller
  names or `color-scheme`, in a `style`; any other attribute that changes the computed `color-scheme`; the system's
  light or dark, contrast or forced colors; the UI's styles adopted after it; the element put in the page after the
  watch began (a host mounts into an element it adds later, and out of the page no color computes). What the host must
  say itself, by `themeChanged()`: a style sheet added, edited or swapped, and an attribute of its own that sets colors
  and no color scheme (nothing cheap tells it from any other attribute). Why by the property's name: a shell writes its
  layout in `style`s each frame of a drag, and none of it is color.
- **One watcher a document**, shared by every watch in it and gone with the last; those told of one change that read
  tokens have them read together: every text, every probe put in, every color, then the calls. Why: a page of twenty
  canvases would be twenty document observers and, at a switch, a style pass or two for each.
- **Colors for a drawing** (`drawing.ts`): what CSS does not paint (a canvas, an exported picture) reads tokens as
  numbers: `readTokenColors(el, names)`, `resolveColors(el, values)` for any CSS color, `readTokens` for text (a font),
  `readTokenValues` for both, `lengthPx(el, value)` for a length. A plain color is parsed (`color.ts`, the one parser,
  DOM-free); any other (`color-mix()`, `light-dark()`, `oklch()`, a system color) the browser computes on probe elements
  inside `el`, written all, then read all, not adjusted under forced colors (each would be the system's text). It is
  read when the theme changes and kept, never per frame. Why probes and not a 1 px canvas: a canvas knows no
  `light-dark()` and loses the channels of a faint color.

## 2. Type

- Five sizes, each with a line height on the 4px grid: 11/16, 12/16 (the UI), 14/20, 16/24 and 20/28 (`xl`, a reading
  page's headings; nothing of the UI). Why: text of different sizes in neighboring columns lands on the same grid.
- Three weights: regular (400); title (500, `--msui-weight-title`) for a view's title, its header and its tabs; strong
  (600) for a section's header, the one action that matters and the other strong labels. Why the title its own: the
  type's first face, Helvetica Neue, has no 600 on macOS, so 600 draws its Bold, and the titles and tabs read heavy (the
  authors: "the panel and tab headings much more heavier and bigger font than they should be"); why strong stays 600: at
  500 the sections' headers and the actions read too light (the authors: "the previous version used heavier one and that
  was fine").
- **Secondary text** (`.msui-muted`): a note, a description over a form, an empty list's line: the `muted` ink. Why a
  class: an app's view says "secondary" without knowing the token.
- **Sizes by role**: a view's title 12 title weight, as a tab is; a section's header (an `Expandable` well's) 12 strong,
  set apart from the title by the header it sits in (§8.1: the frame's top, its height, its hairline), not by size;
  rows, labels and values 12 regular; a heading over a group (`ViewHeading`) and captions 11. Why the title at 12: a
  group of one view shows its title and a group of several its tabs (shell › 3.3), so a header changed size when a view
  joined, and a titled panel beside a tabbed one read as two kinds (the authors: "the size is bigger?"). Why wells at
  12: a panel of folded wells at a title's old 14 read as a stack of titles (the author: "the font sizing is off, should
  use smaller font").
- **Labels in sentence case**: a param's label without its own is its name's words (`nameToLabel`, text §2). Why: title
  case reads as a heading on every row, and a name's raw form ("Xr") is no word.
- **Numbers at a fixed precision** where a field is narrower than its value (a vector's three fields: 2 decimals,
  `Vec3Control`; `NumberInput`'s `digits`, `showNumber`), the full value while the field is focused, so what is typed
  starts from what is held. Why: "-19.0573" was cut mid-digit in Move's Position (the author's review, 2026-11-30).
- **Overflow**: text that does not fit is cut one way (§10, Cut text: after a whole word, then "…"), but only variable
  content (a name, data in a row, a file name). The UI's own labels (buttons, choices, options, menu items, tabs) are
  never cut: they fit, their control grows, or their group wraps. Why: a cut label hides what an action does; a cut name
  is still recognizable and has its full text in a tooltip.

## 3. Spacing

- One unit (`--msui-unit`, 4px); the scale is its multiples (4, 8, 12, 16, 24, 32). Every padding, margin, gap and size
  is on the grid; only hairlines (1px) are off it. Why: anything placed by the scale lands where something else placed
  by it does.

## 4. Sizes

- A row is 24px; a form row is a list row; a control is a unit shorter (20px) and centered in its row, so stacked
  controls keep a gap and their text sits where a row's text does; a header is 32px; an icon 16px. Why: a list beside a
  form lines up row by row.
- **A press target is a line of text at least** (16px both ways: a fold's label, a switch, a legend's title, a dot); a
  control's box is 20px; what the shell draws to press (a header's ✕, fold and menu, a band's, a tab) is 24px at least,
  its icon a control's (12px). For a finger each is 44px (`--msui-touch-target`). Why: a smaller target is missed, more
  so by a finger.

### 4.1 Icon sizing

- Three sizes on the grid: `--msui-icon-sm` (12px), `--msui-icon` (16px), `--msui-icon-lg` (20px). An icon is never
  taller than its text's line height.
- **By what the icon does:**
  - 16px where an icon identifies an object: in a list or tree row (24px), a header, a default (24px) button.
  - 12px where an icon marks a control or a command: in a 20px control (a small button, a select's chevron, a field's
    clear), in a menu or an option list (an item's icon, a check, a submenu chevron), next to small text.
  - 20px with large text, in empty states, and in a strip of primary choices (`Segmented`'s `lg`: 32px segments, a
    drawing's type at the top of its inspector), where the icons are the choices. Why: 12px text beside a 16px command
    icon reads heavy; an object's icon is what a row is recognized by, so it keeps the larger size.
- **An icon takes its size from where it sits.** The container sets `--msui-icon-size` (a button by its size, a slot, a
  header, a menu); an icon reads it (else `--msui-icon`). `Icon`'s `size` prop overrides it, for the rare icon that
  stands alone. Why: a button and its icon cannot drift apart, and one change to a container's size resizes its icons.
- **An app's glyphs are drawn to Lucide's optical size** (the library's mark, an app's registered glyphs, a caller's
  glyph): about 18 of the 24 units for a compact shape, up to 20-22 for a round or wide one, about a Lucide icon's ink,
  nothing finer than reads at 12px (a hollow circle of r 1.75 or more, a unit clear between parallel strokes). Why: they
  sit in the same rows and strips as Lucide icons at the same size; one drawn larger, heavier or busier reads as more
  important, and detail under a pixel blurs at 12px (the contact sheet: `Components/Icon`, Contact sheet; an app's own
  in its stories).
- **An icon is a name or a glyph** (`IconRef`): a name of Lucide or a name an app registered, or inner SVG markup on the
  24-unit grid, a string starting with `<` (`IconGlyph`), parsed once and cloned like a name; drawn to the rule above.
  Why: an extension's toolbar button must read as its own, and the set cannot name what only an extension has; a glyph
  is parsed as SVG and cut to an allowlist (path, rect, circle, ellipse, line, polyline, polygon, g; geometry and stroke
  attributes), so a script, image, use, handler or href throws instead of rendering. A glyph may fill its shapes in
  colors of its own (an app's symbols: `fill`, an unstroked shape `stroke-width="0"`), sized as any icon. Parts' `icon`
  fields take either, or a state of one, followed (`iconOf`, one rule for every part). Why: a state of a name given as a
  node is its text on the page.
- **One icon needs no set.** `Glyph` (`components/icon/glyph.ts`) draws an icon from its markup, in JSX or as a call
  that gives the element; each of Lucide's is a module of its own (`@molstar/ui/components/icon/lucide/<name>`,
  exporting `lucide<Name>`). Why: a page with one eye loaded the whole set.
- **A small part brings no set.** `Icon` (`icon.ts`) draws any name on the first frame, and so brings the set (`set.ts`)
  to what draws with it: the shell, a toolbar, a menu opened on its own. A part a small page takes alone (a button, a
  tree with its rows' menus, a table, a select, a floating card, the status line, the command menu) draws its own marks
  from their modules and the caller's icon by `IconOnDemand`: at once where the set is there or the name registered,
  else its box, the shapes as the set loads (a load that fails is warned once; the next icon asks again, and every box
  is filled when the set comes). A page with a few names registers those (`registerIcons({ 'undo-2': lucideUndo2 })`)
  and never loads the set. Why: a part whose `icon` may be any name (a button) brought 23 kB of names to a page with
  two.
- **An app registers its named glyphs** (`registerIcons(glyphs)`, `@molstar/ui/icons`: headless, no DOM and no set's
  markup, so a headless host registers without a view), once at its composition; `IconName` widens by `AppIconNames`, an
  interface the app augments with its names, so a registered name type-checks and a misspelt one does not. An app's
  glyph under a name of the set is drawn for it, always, whether the set is there or comes later (the marks a part draws
  from their modules stay the library's); a name another registration has is warned and the first kept; the same glyph
  again is a no-op; the call returns what removes the names it added (a test that registers its own restores: files
  share their worker's registry). A name not registered draws Lucide's `circle-help`, warned once. Why: the package
  names no app's concept; commands, menus and toolbars carry icon names as data, readable and serializable, so a
  registry and not markup at every site.
- An icon's slot keeps its width (`--msui-icon-slot`, 16) whatever the icon's size, so text stays in its column; a 12px
  icon is centered in it. An icon-only button is square at its height, the icon centered.
- Stroke icons scale their stroke with their size (a 24 viewBox, stroke 2): don't resize an icon by transform.
- **Toolbars** (`components/toolbar`):
  - A button is square on the grid, a header's height (`--msui-header`, 32px), with a 16px icon (`--msui-icon`): in a
    toolbar the icon is the label, so it takes the object size. A captioned button keeps the 16px icon, with xs text
    under it (a unit taller: 40px) or beside it (the icon where a square button has it). While its caption is empty it
    is a square button: no caption's padding or gap.
  - A block of buttons is a surface: `--msui-radius-lg`, `--msui-surface-pad` between its edge and the buttons, whose
    radius is concentric (`--msui-radius-md`, §6); the gaps between blocks (`--msui-space-2`) are the grouping. Or
    (`grouping="separators"`) the bar is one block and a hairline (`--msui-line-strong`, an icon long) separates its
    groups, a unit of space on each side.
  - A menu is a surface of 24px rows: a 12px icon centered in the 16px slot at the inset, the text at inset +
    `--msui-indent`, a 12px check or submenu chevron on the inner right edge, hints in `--msui-text-subtle`, a group's
    heading xs muted on the text column. A row that can run is in the menu's ink (`--msui-text`), a refused one in
    `--msui-text-subtle`. Why: muted rows beside subtle ones read as all greyed. Labels are never cut (§2). The chosen
    one of a choice takes the accent text, not bold. A menu below or above its button is shifted by its padding, so its
    icon slot lies under the button's icon. Why: the bar's icons and the menu's share a column.
  - A button with a menu shows a corner mark; with an action too, a press runs it, and a press held (`MenuHoldMs`) or a
    press on the mark opens the menu (as hover does with a mouse that moved there, input §1, a tap on touch). A
    **badge** (`badge`) is a 12px icon on the button's corner, in its color, naming a setting the button works at (the
    picking level on a select button); it takes the mark's place (the mark back while a badge that is a state has none);
    a tap on it opens the menu as the mark does, but a mouse click on it runs the button (the menu opens on hover). Why:
    a mode and its level read as one button, and the level is seen without opening the menu; a click on the badge that
    opened the menu instead was a click on the mode lost (the author: "clicking the selection mode icon in the toolbar
    doesn't always accept the click"). It is 2px in from a square button's corner and over the same 6px of the icon at
    every height (32, the toolbar line's 28: the icon moves up and left there). Why: nearer, the two stroke icons read
    as one tangled shape.

## 5. Alignment

Things that belong together visually share a column; each column is a token, so a change moves everything on it.

- **One inset** (`--msui-inset`, 12px): a header's, a row's and a form label's text start that far from their surface's
  edge. A surface pads its sides by `--msui-surface-pad` (4px, so a hovered row keeps off its edge); what is in it pads
  the rest (`--msui-inner`).
- **Icon slots** (`--msui-icon-slot`): a row's icon has a fixed slot, kept when empty (`.msui-slot` without content), so
  the text after it starts in one column with or without an icon. A labelled button in a view toolbar puts its icon in
  the same slot, centred: its icon on the centre line of the rows' icons and chevrons under it, its label on their text
  column (the author: "the chevron on the left and the button icon over it should also line up"). A list without icons
  uses `.msui-row-plain`.
- **A tree's level is a step** (`--msui-tree-indent`, 12px, as a form level; `--msui-level`): a child's chevron sits a
  step right of its parent's, not under its text. Why: a tree goes several levels deep in a narrow panel, and a slot a
  level (20px) pushed the deep rows' text off it. `--msui-indent` (slot + gap, 20px) stays for what lines up under an
  icon's text: a menu's labels, a list's items.
- **One label column** for every form (`.msui-form`): `--msui-label` (112px), or wider when a form's longest label needs
  it, up to about half the form's width; in a narrow form, at most 40% of it (the form is a size container), so the
  values keep room at a docked group's least width; one width for the whole form, so values line up across its sections.
  Labels never wrap: a label past the cap stays on one line and is cut (§10), with its full text in its tooltip. Why: a
  wrapped label makes a row two or three rows tall and breaks the form's rhythm; a field's label is the name of a
  parameter, recognizable from its start.
- **Nested form levels keep one value column.** A group, a choice's settings, an advanced fold or a list item inside a
  form is a level deeper: its labels indent by a form level (`--msui-form-indent`, 12px: form labels have no icon to
  align under, so a level is a step of the scale, not the tree's slot) inside the same label column, so every field at
  every depth starts on the same value column. Why: values that share a column can be compared at a glance; a form that
  steps its fields right at each level reads as a tree, not a form.
- **A header's description goes to the end** (`Expandable`'s `trailing` with `fixedTitle`, every well): the title at the
  start, the description in the room left, aligned to the end against the chevron (a gap before it, never under it),
  muted: a name and what trails it (§10, `CutLine`), so the title is cut only once the description is gone. Why: the
  descriptions of a list of wells line up on one edge instead of trailing each title at its own length (the author:
  "maybe the panel descriptions should be right-aligned?").
- **One section row**: a well's header (`Expandable` `well` or `flat`) ends in its chevron at the row's end whatever its
  title does; `SectionList` draws a slot's sections with `fixedTitle`, as a host's own wells (Home's load actions), so a
  built-in section and an extension's are one row. Why: Home's wells had the chevron after the label, the extensions'
  sections at the edge (the author: "the top level ones should get the arrow all the way to the right").
- **A field's help sits on the inset** (`forms/params/help`): its quiet box from the label column of the row's level to
  the form's end, as a control's box or a strip's well, its text a control's inset in; never past the inset to the
  card's edge. Why: a box reaching past the column read as full-bleed under a padded header (the author: "the 'data'
  help is missing padding (again!)").
- **Values start where controls write** (`--msui-control-inset`): a plain value (`.msui-value`) starts where a control's
  text does, so read-only and editable rows line up.
- **A control sits in a row** (§4): a form beside a list lines up row by row.
- **Numbers by place** (`.msui-num`): tabular, right-aligned; units in their own column. A params form writes a number's
  unit (`ParamsForm`'s `units`, by the param's name: "%", "×", "Å") after its field, muted; a slider reads it with its
  value (`aria-valuetext`).
- **A field error** (`ParamsFormModel.setError(path, message)`, `errors`, `error(path)`; a path is `name`, a group's
  `group/name`): a check on what is being typed, before anything runs (an id in the wrong shape, a key already used).
  The controls the field's label names are `aria-invalid` and `aria-describedby` one line under the row, on the value
  column at the control inset, `--msui-danger`, the type's xs; the control is ringed in the same color. The line is made
  at a field's first error, so a form with none adds nothing to its rows; while an error is set, a control drawn again
  in the field (a choice's params) is marked too (one observer of the field, only then). Why: what a person typed is
  corrected where it was typed; a command's failure after it ran goes to the status line instead, never under a field
  (visual-language B9).
- **Long text** (a multiline text param: a description, a script) is a block at any width: its label over it, the field
  the whole row, six lines tall by default and resizable. Why: a paragraph in the value column is a few words a line
  (the author: "the description for the snapshot should be full width and taller by default").
- **The narrow form**: a slider keeps its track wherever its row is side by side, so the value column beside a label is
  never under 120 px: under 280 px a label is capped at 40% of the form (not half), and under 220 px inside its padding
  (a docked group near its least) each label goes over its value (a switch stays beside its label). A slider drops its
  track (and keeps its number, a container of its own) only under 100 px, a last resort no form reaches by itself
  (stacked at a docked group's least it is 150). Why: a 48 px number box beside a track under 20 px is neither a slider
  nor a field, and a fading label beside a squeezed value hides both; a form of long labels at the docked width (a
  half-width label column) left its sliders a number alone (the author: "this is now wrong ... with just the text value
  without a slider").
- **Reordering** (`components/reorder`, `reorderRows`): the list it drives gets `.msui-reorder`, and the foundations
  draw its marks: the row moved at half opacity, a 2px accent line on the text column where it would land; the handle is
  the caller's (a grip, marked `data-grip`, the row's picture, or the whole row). A press on a button, link or field
  inside the handle starts no drag (it keeps its own click); where the whole row is the handle, a press is a drag only
  past a 4px slop, and released within it is the row's click with the release's modifiers, and its focus (the drag's
  pointer capture sends the browser's click to the list); a grip's press is never a click on its row. A grip is
  `ReorderGrip` (`reorder-grip.ts`): a button in the row's trailing actions, its ArrowUp and ArrowDown moving the row a
  place (its `aria-keyshortcuts`), the focus kept on the moved row's grip and where it went said ("2 of 3") by the
  announcer (dom §7). A list that can be reordered is dragged: arrows are the keyboard's path, never buttons as the only
  control. Why: every reorderable list looks and moves the same, and no view styles the gesture's marks again.
  - Across a strip (`axis: 'x'`): the middles read along it, the line on the item's side in the middle of the room
    between two (inside the item at the strip's two ends, where nothing cuts it); Alt+← → on an item moves it a place,
    an end taking the key too. Why: the browser's own Alt+← is Back, and a strip's items have no grip to press the
    arrows on.
  - On both axes a drag held within 32px of an end of what scrolls the list, or past it, scrolls it, faster nearer the
    edge, the line following. Why: a place out of view is otherwise reached by several drags.
  - A finger on a whole-row handle is the browser's (a swipe scrolls, a tap clicks) until it was held 350ms; from then
    it drags. Held still on a row with a context menu it opens that. Why: a strip of cards leaves no bare place to
    swipe.
  - Escape cancels the drag and nothing else (dom §6, `dragEscape`).
  - The item moved has the focus it had, or its grip, once the list shows it there, and its place is said; a host may
    show it later (2s waited), and a focus the person moved on stays. Why: an element put elsewhere in the page loses
    its focus, and the next key would go to the page.
- **Forms of one section share columns** (`FormGroup`, params-form): several `ParamsForm`s in one section are subgrids
  of one pair of columns, so one label column fits them all and the values start on one column; a section of the group
  with its own rows (`FormGroupSection`, named) keeps its forms on those columns. Why: a card's look groups each with
  its own label column put their values on different columns.
- **When a strip fits** (`Segmented`; `segmented/fits.ts`, `segmentedFits`): a strip is for a mode the person flips
  while working (Interact | Select, Tracks | Text, an axis, a list's view), of two to four one-word names (their count
  times the widest 32 at most, in drawn characters, `textWidth`: a grapheme one, a CJK, fullwidth or emoji one two; four
  of eight, two of twelve) or two to six icons (the strip's `iconOnly` and an icon on every option: the flag alone does
  not make names icons), so it is one line at a docked panel's width. Anything else is a `Select` in a labelled row: a
  format, a method, a scheme or a language picked once, however few its options; a set that grows (open panes, outputs)
  is a strip while it fits and a `Select` past it. A boolean is a switch (a param's `Toggle`, a `SwitchRow`), never two
  segments. A form never draws a strip: its choice is a select, its boolean a switch, an on/off case a switch with its
  settings (params §2). `Choices` is a form row of primary picks with their icons (Show as's types) or of one-click
  actions, on columns it declares. Why: strips everywhere made forms tall and a long name wrapped one segment alone onto
  a second line (the author, 2026-11-27: "I think going with dropdowns for these is better. The 'segmented' … select
  should prolly be used in a more targettted way"). A strip of modes carries an icon on each (with its name where the
  names fit: Export's Image | Animation; alone where they would wrap, its name in the heading and the tooltip: Color's
  Kind, a layer's Type). ui's uses: the tool chip's modes (Measure's four kinds: a strip); the command menu's second
  control (a query's language: a `Select`).
- **A strip on a raised bar has no well** (`SegmentedStrip`'s `bare`: a tool's chip; a toolbar's block): the bar is the
  surface, its segments are the bar's buttons (`--msui-segmented-bare-height`, `--msui-radius-md`), the chosen one drawn
  as a tool that is on (`--msui-control-active`, `--msui-selected-edge`). A well is for a panel or a form. Why: a raised
  segment in a well in a raised bar is a box in a box in a box, its pads adding up.
- **Strips that wrap** (`Segmented`, `Choices`: `choices/even-columns.ts`): an even grid, every choice one width (the
  widest one's content, measured at the first layout, each resize and each font loaded: `document.fonts`'
  `loadingdone`), as many on a line as fit and sharing its width (`repeat(auto-fit, minmax(min(<widest>, 100%), 1fr))`);
  a strip that does not fit wraps to lines on the same columns, the last one left on them, never stretched or one choice
  centred alone. A strip of names fits one line or is a `Select` (when a strip fits, above); wrapping is the narrowest
  widths' last resort (under 180 px). Why: a flex row that wrapped left "Plane" alone in the middle of a second line,
  and shares by content made segments of every width (the author: "a wrapped strip looks broken"). `Choices` wraps so;
  `Segmented` never does: it is one line (`grid-auto-flow: column`).
- **A strip in a narrow container** (`Segmented`): its label (the caption) is a row above it at every width, never
  beside it. The strip's line (the even columns, `segmentedFits`' width in pixels a name: seven a character, a side pad
  each) is compared with the width of its well, not of the strip: the well is what the container gives it inside its
  padding (a block's strip has some). Past it (a pixel's hysteresis) the strip is narrow (`data-narrow`) and a `Select`
  of the same options, named by the same label, the pick kept, takes its place; the well stays hidden in its cell, so
  the width read is the same either way. Nothing is decided at no width (a hidden strip: it builds and loads nothing). A
  strip of content width (a flex row's item, a corner) is that line and never narrow; one in a toolbar is one line by
  its role and never a select. Why: a strip squeezed to wraps left one choice alone on a line; a select keeps every
  option and one row.
  - **Lazy**: the select's module loads (`select-load.ts`, one load shared by every strip) when the line comes within a
    tenth of the width, and the strip is narrow only once it is there; until then it stays as it is and the arrival
    measures again. A line past the well before the select takes its place (the load, the swap's frame) is clipped to
    the well (`data-narrow-pending`), never drawn past its box; the swap, or the line fitting again, takes it off. A
    failed load is tried again once in the next frame, then at the next measure; the retry failing too takes the clip
    off (no select is coming until then: the strip is not kept cut, nor its focus ring), the next measure clipping again
    while it loads. A strip that left the document while it loaded is left alone. Why: a strip that always fits never
    pays for the select, and a cold first paint never spills the strip over its neighbours.
  - **The swap is in the next frame**, never in the observer's callback (it changes the observed well's height, a
    resize-observer loop). A measure that answers as the strip already stands drops a swap still waiting (a width that
    came back inside the frame); one disposed or removed before the frame never swaps.
  - **The focus follows**: a segment's to the select's button, and back to the picked segment, only when the focus is
    there at the swap (it moved elsewhere: left alone); an open list is closed when the strip returns.
  - **Two parts**: `SegmentedStrip` is the strip with no fallback (never a select: a strip of content width carries
    nothing of the fallback); `narrowFallback` (`narrow.tsx`: the measure, the load, the swap, the focus) is what
    `Segmented` hands it as its `fallback`. `segmentedFits(options, iconOnly, width)` answers whether names fit for a
    host that knows the width.
- **Captions** (`components/caption`): a strip of shortcuts (`Segmented`'s icons, `Swatches`) carries no label of its
  own; a caption over it names the control muted and its current value strong ("Type **Outline**"), on the strip's
  column, a unit above it (the components' `label`; `valueLabel` names a value the strip has no shortcut for). It is one
  line at any width: the name keeps its width, the value is cut (§10). Why: the caption says in words which one is
  picked, also when the strip cannot show it; a label beside the strip only repeated what its icons show; a value that
  wrapped pushed the strip down as the pick changed (the author: "No wrapping at 180: keep the strip in place").
- **On the grid** (§3, §2): sizes, gaps and line heights.
- The Alignment stories draw the columns over a panel built with the primitives, and over the same content laid out ad
  hoc.

- **What loads is a placeholder in place** (`components/skeleton`): its shapes on the columns and lines of the content
  that replaces it (a row's slot and text column, a label and a control, text lines), shown after a moment (300ms), so
  nothing moves when the content arrives and a quick load shows nothing. Its shapes pulse together (opacity only); its
  words are text in a polite status region (said as it appears), and the area that loads is `aria-busy` meanwhile
  (`Loaded`), not the status region (busy would hold its words back).

## 6. Shape

- Radii by role: `sm` (2px) inline marks, `lg` (8px) surfaces, `md` controls and rows inside a surface. Elevation only
  for what floats, its edge and its shadow one token: `--msui-float` (a toolbar, a card, a tip), `--msui-overlay` (what
  opens over them: a menu, a popover). The edge is inside the box: a parent that clips never cuts it. A panel whose
  content fills it to the edge takes `--msui-edge`, outside, with the shadow alone (`--msui-shadow-float`,
  `--msui-shadow-overlay`). Layers: `--msui-z-*`.
- **Squircles** where the browser draws them (`@supports (corner-shape: squircle)`): `--msui-corner-shape` is `squircle`
  there, `round` elsewhere, and the reset sets it on every element of a root, so one token switches a subtree. A
  superellipse reads tighter than a circle at the same radius, so with squircles the radii grow by half (`sm` 3px, `lg`
  12px). Why: a squircle's curvature starts gradually, so a corner joins its sides without the visible kink of a
  circular arc, and nested corners stay calm.
- **What an app may set** on a root, and every part follows: `--msui-bg`, `-fg`, `-accent` and the states' colors (§1),
  `--msui-font-sans`, `--msui-font-mono` (code, the numbers under a sequence), `--msui-radius-lg`, `-md`, `-sm` (a bare
  `0` too). Fonts, sizes, corners and motion are set at a root only, not again by a theme inside it (the stage's ink
  over the canvas, a float), which takes them from around it; colors are set by each theme, so those go on every
  `[data-msui-theme]` of the app's. A corner is one of the three, or no corner: a circle, a pill (a switch, a count, a
  scroll bar's thumb), a line's end. A drawing reads them as numbers (`lengthPx`, §1.1). `packages/struct/viewer`'s
  `_test/look-tokens.test.ts` reads every part's CSS for it.
- **Nested corners are concentric.** An element inset by `p` inside a parent with radius `R` takes radius `R − p` (never
  below 0): both curves share their centers, so the gap between them is even all around the corner. A larger inner
  radius bulges toward the parent's corner, a smaller one leaves a wedge of extra space there. `--msui-radius-md` is
  derived this way from the surface (`--msui-radius-lg` minus `--msui-surface-pad`), so a row or control inside a
  surface is concentric by construction, with round corners and with squircles. Compose further levels the same way:
  `max(0px, calc(<parent radius> - <inset>))`; where the inset is the radius or more, the inner element is square or
  takes `sm`.
- **A popover covers its column**: opened from a panel (a surface), it takes the panel's left edge and width, never
  wider, and pads its sides as the view does (§8.2), so its title and its form land on the view's columns; where there
  is no panel, it is as wide as its content, from a new docked group's width (280) to 340px. Why: a floating panel wider
  than the column it opens from overhangs the layout and reads as detached from it; a form in it is a size container
  with no width of its own, and without the floor it was squeezed to its button's width.
- **A control on a popover** is a step above it (`--msui-control` and its hover set by the popover): the popover has the
  raised step, a control's own, so a button at rest had its color and read as text.
- A fill that touches its parent's edge (no inset) takes the parent's radius on the touching corners and none inside.
- **Picked tiles** (`Swatches`, any strip of painted choices): the picked one is ringed by `--msui-picked-ring` (2px of
  `--msui-focus`) at `--msui-picked-offset` (2px) outside it, an outline, so it follows the tile's radius and corner
  shape (concentric); tiles are two units apart, so a ring keeps a unit clear of its neighbour. Tiles take the controls'
  shape (`--msui-radius-md`), 32 × 24 (a header by a row), in a strip padded a unit above and below, on one line while
  they fit narrowed to square (24), else on even lines of one set of columns (`swatchColumns`: nine at seven a line are
  five and four, never seven and two: a tile alone on a line reads as a stray). A tile's paint (`swatchPaint`): one
  color flat, several a gradient (a scale), or with `bands` side by side in equal bands (a theme's categories: a
  gradient between them reads as a scale). Why: a thick box around a tile outweighs the colors it marks; a thin
  concentric ring marks it without covering them.
- **A color to set is set in place** (`Swatches`' `color`): the `dot` tile (a single color the person sets: Uniform) is
  painted with that color; its first press picks it, a press on it picked (Enter or Space too) opens `ColorPicker` in a
  `Popover` from the tile, over the panel's column, as a `ColorTile`'s does; Escape closes it, the focus back on the
  tile; nothing above it moves. Every strip with a Uniform choice does so (a layer list's quick section; a selection's
  Color). Why the second press: picking Uniform is a choice of theme as any tile's, its color the next step (the author,
  2026-11-26). Why: a uniform color picked from the strip then had to be found again in the form to change it (the
  author: "the "uniform" color should likely get a color picker popup when clicked? so it can be adjusted in place?").

## 7. Motion

- `--msui-motion-fast` (100ms: hover, press, a chevron), `--msui-motion-base` (200ms: what opens or closes),
  `--msui-motion-slow` (360ms: what only fades); `--msui-ease` (out) and `--msui-ease-in-out` (opening and closing).
- Move what the eye follows; pick the move by what must not change (grow in a flow, slide a panel, fade what keeps its
  size); transform, opacity and grid tracks only; nothing on a first render or for rows of a list. Every duration is 0
  under `prefers-reduced-motion`.

### 7.1 Transitions

What enters and leaves the UI, one vocabulary (tokens `--msui-enter`, `--msui-exit`, `--msui-rise`, `--msui-ease-in`):

- **Enter slower than leave.** What enters takes `--msui-enter` (base, eased out: it arrives and settles); what leaves
  `--msui-exit` (fast, eased in: it gets out of the way). Why: arrival is what the eye follows; a departure that lingers
  delays what was asked for.
- **A float rises from its anchor** (`msui-float-in`: fade, and `--msui-rise` from the side it opened on; `Floating`
  marks the side it took, a flip included). Every floating layer (a select's list, a popover, a menu, a context menu)
  enters this way and leaves at once: a pick or Esc is done. Over its field (a select) it only fades, so the current
  option stays on the field's text. A list to pick from (options, a menu) enters fast (`--msui-motion-fast`): it is
  waited on; a panel (a popover) at `--msui-enter`. Each layer sets both offsets itself: they are custom properties,
  which inherit, and a layer inside another (a select in a popover, a submenu) must not rise by its parent's.
- **A fold grows and shrinks** (`Show`'s `reveal`): to its height on opening, back to nothing on closing, both over
  base, eased in and out. An `Expandable` grows only on a person's press, once: never when a view mounts or restores a
  kept open state, nor again when its view is shown again (a kept body put back, a tab). Why: a well left open that grew
  in again on coming back to Home "looks weird" (the author). What slides or fades in (`reveal` `side`, `fade`) enters
  at `--msui-enter` and fades out at the exit. The closing plays through the runtime's `Motion.close`, installed with
  the styles (`adoptStyles`, so any root that takes them, `styles/transitions.ts`); without Web Animations or under
  reduced motion the content goes at once. The durations are registered `<time>` properties, so the closing reads them
  resolved whatever a theme wrote (a `calc()`, a `var()`).
- **A tree's fold moves as one block** (`components/tree`, tree §3): a node opened by hand brings its rows out from
  under it in one clip while the rows below move with them (enter); closed, they go back under it (exit) and leave
  after. Only that: the rows of a list otherwise never animate (below).
- **A swap crossfades in place**: what replaces content in the same place (a placeholder by its content: `Loaded`)
  shares its cell; the old fades out (exit) as the new fades in. Nothing moves when the two have the same shape (§5,
  placeholders).
- **Not animated**: a first render, the rows of a list (scrolling, filtering), what follows the pointer, values that
  change in place (a number, a label). Why: motion there is noise, and costs on hot paths.

## 8. Shell

The shell's sizes and how a view's content is composed (`shell/shell.module.css`, `shell/view-frame.tsx`,
`components/view/`); the shell's behaviour is its own spec (`shell/_spec/README.md`). Why: views from different apps and
extensions, docked or in a window, line up as one UI only if none sets its own padding, gaps or type.

### 8.1 Sizes

- **Rail**: 40 wide (`--msui-shell-rail`), padded by `--msui-surface-pad`, so a button is 32 wide. A button is 32 tall
  (`--msui-shell-button`) from a shell height of 620, 28 from 520, 24 below (container queries on the shell, equal to
  `RailSteps` in `rail.ts`); a captioned one a caption (`--msui-shell-caption`, 12) taller. Its icon is 16 (it names an
  object, §4.1). Sections are a hairline apart (a unit short of the rail's edges) with a unit of space on each side (8
  in all, `RailSectionGap`); in the foot (More, the foot's views, the tools, Hide) space alone.
- **A docked view's header beside the rail** (`--msui-shell-head`) is the rail's padding plus a button: 4 + 32 = 36, so
  the content starts where the rail's first button ends. Why: the header and the rail read as one band, the open view's
  button level with its title.
- **A window's and a lower group's header**: `--msui-header` (32).
- **A column folded to its edge** (`--msui-shell-edge`, shell §3.3): 28 wide, a 24 button (its 16 icon) and two pixels
  each side; its groups a hairline apart as the rail's sections. Why 28: an icon button and its inset, the narrowest
  strip that still names what it holds.
- **A badge** (`--msui-shell-badge`, shell §2 badges): a pill 14 high (at least as wide) in the accent, its text 10 in
  the accent's ink, at a button's top right, 2 out; on a tab, a rail button, an edge button and the folded bottom
  group's button. Why the accent: a count is the one thing on a folded part that asks to be looked at.
- **Hairlines are half a line** (`--msui-shell-line`, half `--msui-line`): the shell's parts are told apart by their
  surfaces first, a line only where two of one surface meet (the column and the rail, the rail's sections, a group under
  another, the footer). Why: the shell frames the app's content; its lines should not compete with it.
- A splitter's hit area is 8 (`--msui-shell-splitter`), centred over the hairline between the nodes. The compact
  layout's bar is 44 (a touch target).

### 8.2 Columns

- **A view pads its sides by 6** (`--msui-view-pad`, on the frame; off the grid on purpose): its blocks (sections'
  wells, a form, rows) sit that far from its edges. Why: a surface pad (4) read as cramped against the panel's edges and
  the rail, two units (8) as loose.
- **Text on one column**, the view's padding plus a block's own (`--msui-inner`): 6 + 8 = 14. The header pads its start
  by the same sum; each block in the body (a section's header, a form, a list's rows, `ViewToolbar`, `ViewEmpty`,
  `ViewError`, `ViewHeading`) pads `--msui-inner` inside the body's padding; any other block (a strip under its caption,
  a caption, a plot, a preview), in a body or a section's well, takes `.msui-block`, which pads the same; a strip
  (`Segmented`, `Swatches`: `data-strip` on its root) that is a direct child of a `ViewStack` or a section's body gets
  it from the container, so a section's strips, forms and footer share one left edge. A strip that does not fit becomes
  a select (§5, a strip in a narrow container), never overflows. A view never pads its own content again. **A slot that
  takes another's content** (a section's body, a popover, the command menu's own form) pads as the view does, never
  zero, so a form or a row lands on the column and a `.msui-block` with it; a block that pads nothing (a bare strip) is
  the one mistake left, and it shows as a block left of the column. Why: the container owns the column; a slot that
  leaves it to its content puts the content on its edge. A field at either end of a `ViewToolbar` (a search) is the
  exception: it pads its own text, so its box sits at the block edge, in line with the sections' wells, and its text
  still lands on the column; so does a labelled button at its start (its icon on the column, over the rows' icons). It
  is the toolbar's direct child, never wrapped (the toolbar stretches it): a wrapper hides it from the rule and puts its
  box on the column, its text a step right of it.
- **Trailing controls end on one column**, a unit inside the text column's mirror (18 from the right edge): where a
  field's chevron ends (the view's padding, the form's `--msui-inner`, the unit a field keeps after its chevron: 6 + 8 +
  4). The header pads its end by the same 14 and a sm icon button's 12 icon sits 4 inside it; an `Expandable`'s chevron:
  6 + 8 + 4. Why: a view's header actions, its sections' chevrons and its fields' chevrons are read as one column.
- **Tabs** in a header start at the view's padding (the header's start padding less `--msui-inner`), each padded by
  `--msui-space-2`, so a tab's icon is on the text column.

### 8.3 Heights and rhythm

- **Under a strip of tabs** the body starts two units down (8), not one: the open tab's accent line is an edge the first
  row would otherwise sit on.
- Heights: a docked header 36 (§8.1), a window's or a lower group's 32; a section header 32 (`--msui-header`; flat, a
  row); rows, form rows and `ViewToolbar` a row (24); controls 20.
- The title is sm (12/16), strong (as a tab), one line, cut where it is long (§10); the header's parts are a unit apart.
  A view's `kind` (what the title names: "Colour" under "Appearance") follows it, sm, regular, muted, whole or not at
  all: it trails the title (§10; the title is what the view is for).
- The body pads a unit (`--msui-space-1`) at top and bottom. Its top-level blocks are two units apart (`--msui-space-2`,
  the body's gap, `ViewStack`'s default and a `fill` view's parts: its toolbar and the list under it, so a hovered or
  picked row never touches the control above it); sections one (`ExpandableList`, `ViewStack gap="sections"`). Only the
  outermost `ViewStack` fills the body; a stack inside it takes its content's height, so nothing below a fold moves when
  the fold opens. An open section has a unit under its header and two at its bottom (`Expandable`).
- **A section's action is in its well** (`Expandable`'s `footer`, an `ActionFooter`): its last row, two units under the
  body's content and a unit above the well's bottom; set defaults at its start, the action (the accent) at its end. A
  view's own action stays in `ViewFooter`. Why: the action belongs to the section's settings, and a panel of several
  sections has one action each.
- `ViewEmpty` pads two units around its line and its action; `ViewHeading` two units above it, xs strong muted.

### 8.4 Composition

- **Order**: header → an optional `ViewToolbar` for the whole view (a search, filters, Add) → the content (sections, a
  form, a list) → an optional `ViewFooter` of actions (an `ActionFooter`). The footer is not in the scroll: written
  anywhere in the view, it moves into its body's footer slot, under the `ScrollArea`, at the view's full width with its
  padding, a hairline above. Why: in the scroll, its fade washed over the footer and its bar ran past it. An
  `ActionFooter`'s action is a filled box (§8.5): it ends on the fields' edge, under their boxes.
- **Long forms**: a view of several forms (settings, a canvas card) takes one search in its `ViewToolbar`: `formSearch`
  (a form's `searchParams` as a state, a section's and a form's title taking their words first) drives each
  `ParamsForm`'s `search`; a section with no match hides, one that matches opens over the person's own open state, which
  returns when the search is cleared. Why: past a screen of rows, finding a setting by scrolling and unfolding is the
  author's complaint.
- **No heading over one row**: a section or a form that shows one row (`shownRows`) draws no heading over it; the row's
  own label names it (it stands alone, or joins its neighbour's section). Why: "Occlusion" over the one row "Occlusion"
  says it twice and costs a line. The forms apply it, and a view of several forms to each.
- **Parts stacked in a view** that each want the view's height (History's steps over its Log, a tree over its inspector:
  layers, the state tree, a list of notes) are a `ViewSplit` (`components/view/view-split.ts`, a module of its own, off
  an app's start); any other resizable split is the shell's (its layout's splitters). **One ratio of the room** (the
  lower part's share, half by default: each part's share its grow factor over a zero basis, each scrolling inside its
  part, a size container: a virtual list in it is `listHeight` high, its rows, at most half the part, at least seven
  rows), so what a part shows (rows folded or opened, an inspector filled) never moves the divider and a resized panel
  keeps the ratio; `alone` while what the lower part shows is in another place: the upper has the room, no divider; the
  divider the footer's hairline across the view's width with a hit area, the part under it a step below it, a focusable
  `separator` (its value, least and most in percent, said from the start) moved by drag, ArrowUp/ArrowDown (16 px, Shift
  64), Home/End, each part at least `min` (a kept share clamped to the panel, again as it resizes; a panel shorter than
  two leasts split evenly, neither part at 0 px), the lower part's share told once a gesture (`onResize`) for the app to
  keep. Where it was let go it stays: a release that comes as a cancel (a capture lost) is kept as one, and a resize
  before the app's keep comes back shows the share let go (the author: "trying to resize the inspect panel often snaps
  back"). Each part's clip box takes the panel's end padding (`--msui-scroll-edge`), so a list's bar at the panel's edge
  is not cut off (the author: "scene tree is missing slider"); a list that fills a panel (`ScrollArea`'s `edge`) keeps
  its bar shown while it overflows. Why: the author, "maybe add border between the scene tree and inspect?", "the log we
  should show together with history"; neither list fits its content; a tree that hugged its rows moved the inspector
  under it as rows folded (the author: "i would like to ratio between the tree and inspect to stay the same so it the ui
  doesn't move"). **A part is as tall as its content** (`ViewPart`: a list's rows, shrinking to scroll when the parts
  under it leave less), the room left under the last part; `ViewPart fill` (`data-view-part="fill"`) takes the room on
  purpose (a list in a split's part). Why: a list of a few rows filling its part left an empty band over its editor (a
  list of notes).
- **The bar** of everything that scrolls is `ScrollArea`'s (a view, a menu, a popover, a select's options, a card, a
  legend, the stage's column, a band, code and tables in text; not a strip of tabs, which shows none): an overlay at the
  inline end, shown while it is pointed at, scrolled or holds the focus. **It never lies over text**: its thumb is in
  the last 6px, so a view's side padding holds it, and an inspector's scrolling body reaches through that padding
  (`PinnedHeader`: `edge`); content with less at its end gives it 8px of its own while it overflows (`gutter`; across,
  at its foot). The 8px narrow the content and never widen it, so what overflowed still does. At its end the wheel stops
  where it floats, and goes on to the page where it lies in one or in a band (`chain`). An area that is all its surface
  holds takes the surface's round corners. Why: a menu opens with its corner at the pointer, and the row pressed stays
  marked only while the pointer is past that corner. Why one: the browser's bar takes its own width on one system and
  covers the last letters on another.
- **One scroll**: the body is the one `ScrollArea`; a view that virtualizes or plots (`fill`) fills the body and scrolls
  its own parts. Never a scroll inside a scroll.
- **Actions**: the view's own in its header (`actions`: ghost, sm icon buttons) or its footer (labelled); an action on
  one item on its row; the rail holds views and app-wide tools only.
- **Empty, loading, error** (from one state: §8.6): empty says what goes here and how to get it, one muted line and an
  action, at the inset, not centred in a void (`ViewEmpty`); loading is a skeleton in place (§5); an error is a line in
  the content, in the danger color with a 12 icon and what to do (`ViewError`, `role="alert"`; `quiet`, `role="status"`,
  where nobody pressed for it), not a toast. What hides a control's effect is a muted line right under the control with
  the way out (`ViewNote`): a control that seems to do nothing says why where it was pressed.
- **Width**: a view works at a new docked group's width (280, `DefaultGroupSize`) and stays usable down to the least a
  place gives it (a docked group 180, `MinGroupSize`; a window 240 × 160, `MinWindow`); labels are never cut (§2), names
  are (§10).

### 8.5 Primitives

A view (an extension's too) composes these and sets no padding, gap or type of its own:

- `components/view/`, each file taken alone and none knowing a shell: `ViewStack` (a run of blocks, `gap` `blocks` or
  `sections`), `ViewToolbar`, `ViewEmpty`, `ViewError`, `ViewNote`, `ViewPart`, `ViewFooter`, `ViewHeading`
  (`blocks.tsx`), `PinnedHeader`, `ViewSplit`, `ViewRow` and `RowOptions` (`row.tsx`), `SwitchRow`, `RowMore`. Around
  them the shell's `ViewFrame` (header and body; `viewBody`) and `SectionList` (`shell/section-list.tsx`: a slot's
  sections as `Expandable`s). Why apart: a list or a log outside a shell needs a row and an empty line, not a shell.
- **A row** (`ViewRow`): the `.msui-row` columns (a slot kept when empty, the text, what trails), `level` indenting a
  slot per level; its text one line, the label then a muted description that trails it (§10, `CutLine`). It carries the
  side tooltip (`data-tip-row`, its parts `data-tip-part`): while a part is cut off, a card beside the view shows the
  whole text, the parts joined by " · ", at the row's height and the parts' sizes and weights (§10, cut text). Why: a
  name is data a person needs whole; a card beside the panel shows it without covering the next rows. A row of the
  host's own (`content`: a playback bar in a tree) fills the text column in place of the label and description and
  shrinks with it, never in the trailing column (which keeps its width and would run past the row's edge). A list of
  facts (label and value, no icons) is `plain`: no slot, its text on the column; a list of things keeps the slot even
  when empty.
- **A row that turns a thing on or off** (`SwitchRow`): a plain row, its label the row's width, what it does or runs on
  as the description, its actions (Reset, an options fold's toggle) trailing, the switch last and always shown. Never a
  form's one-row form: a form gives the label its label column (half the row at most) and the switch the value column,
  so a list of switches reads as cut labels and switches mid-row. Its trailing actions are square icon buttons
  (`Button`'s `icon`: a registered icon's name is drawn as its `Icon`, never as text), so the description is cut before
  them (the row's rule, whole in the side card), never cut mid-word under a label that showed on hover (Settings'
  Options drew "sliders-horizontal" over its description).
- **A list may offer a compact and an expanded view**; expanded rows are `lg` (`ViewRow` `size`): a picture and two
  lines. Two rows high (48), a media slot (64 × 44, the picture's aspect, the small radius) in place of the icon slot
  and kept when empty, the label over the description, each one line; what trails centred, on hover as in a compact row.
  A row without a picture holds a tile there (`data-media-placeholder`: the sunken surface, what it stands for centred,
  a number or an icon), never an empty slot that reads as a blank column. Why: a 16 px thumbnail cannot be read, and a
  list of pictures (saved views) needs them read; compact stays the default, one line a thing. Which view a list shows
  is a per-viewer preference.
- **A list's row shows its actions; a tree's row on hover**: a list's rows (Cuts, Measurements, notes, layers, an
  inspector's header) show their trailing actions always; a dense tree's rows (`Tree`'s `treeitem`: layers, the state
  tree) show them on hover (or the keyboard's focus in the row, their menu open, or the row picked; always without hover
  or with a coarse pointer: the hover reveal is a fine pointer's): idle, their place is kept but empty (opacity only, so
  nothing moves when they show). Why: a list's few rows each read as something to act on (the author: "should the
  controls be always visible?"), a tree of hundreds reads as its things. A control that says a state of the row (an eye
  showing it is hidden, a mark that it has its own look) always shows: a button with `data-row-state`, or a mark that is
  not a button. What a popover or a menu opened from the row holds (`role="dialog"`, `role="menu"` in the row's slot: a
  layer's color picker) is not a row action and always shows: the rule reached the picker's swatches, which went blank
  after a pick. A drag grip is an action too: in a `.msui-reorder` list a grip (`data-grip`) shows on its row's hover or
  focus and while the row is dragged, its slot kept, always without hover (the foundations). Why: a tree reads as its
  things, not as a column of icons, and a grip is a gesture's, not an action to read (the author: "also only show drag
  grips on hover too?"); a state must be seen without a pointer over it; a touch has no hover, and the picked row is the
  one being acted on.
- **A row's async state**: from a press until its work settles (`Pending`, `components/button/pending.ts`: a key's work
  counted, DOM-free, held by the view's model; `keep` lets go of the rows not shown, `hold` keeps a key a reader outside
  the rows reads, an inspector's header over a row folded away, its release once, a second call nothing), the row shows
  it: the control's look at work (every action's, action §5; shown while the row is idle as a row state), the row
  `aria-busy` (`Tree`'s `working`, a `ViewRow`'s `aria-busy`); every tree and list row that runs async work (the
  layers', the extensions', the state tree's). Why: an eye that starts a load said nothing until it landed (the author:
  "maybe some "async/active" state for the rows?").
- **A control that removes itself** (a Reset once nothing differs, a Done that ends its mode) passes the focus first to
  a stable place beside it (`passFocus`: the eye, the mode's toggle). Why: the focus fell to the body, and the keyboard
  lost its place.
- **Words that can be pressed look it at rest** (`Button`, `ActionFooter`): on the control fill whatever the variant, a
  `ghost` with words included (with an icon too); the accent's fill for the one primary; an edge where a theme's fields
  have one (high contrast, whose fills are too near black). An icon alone is `ghost` without a fill: its shape says it,
  and its place (a header, a row's end). In a joined strip the strip is the box. No caller chooses it: a `ghost` says
  that the action is quiet, not that it is text. Actions in one row are one size and centred on it. Why: a row's "2×"
  that zooms looked the same as a "2×" that only says so (the author: "actions should look like actions?").
- **A thing's few actions** (`ActionBar`, `components/action-bar`; an inspector's header): one line, at most `max` (3)
  with their words, the first the most wanted, the rest in "…"; short of room the words go first, all at once (an icon
  alone, its name its tip; one without an icon keeps them), then the last actions, into "…". Measured, not estimated
  (`fitCompact`), again when what it shows or its room changes. They are a menu's items, so one is the same in "…", and
  one with `items` is a button that opens them. One that cannot run keeps its place with its reason; one whose command
  is not there takes none. Where every action must stay in sight, `ActionToolbar`, which wraps.
- **An action is a button, content is a row** (`ActionToolbar`, `components/button`): a block's actions are one toolbar
  row on the text column at a control's height, never text rows nor ghost text: a plain action an icon button named by
  its verb (its tooltip; its label shown where the toolbar is 400 px or wider, a container query), a menu action its
  short label and a chevron, an action whose icon says too little alone `labelled`; groups a gap apart from 300 px; it
  wraps by whole buttons. An action that cannot run now keeps its place, greyed and focusable (`Button`'s `reason`:
  `aria-disabled`, the reason its tooltip and description), never hidden or `disabled` silently. Why: the author, "the
  UI feels like 'all text' and it's not clear which is action"; a grid of labelled buttons took too much room ("just
  using an icon toolbar wouldn't be better?").
- **A row with options** (the row pattern): its trailing column the options toggle (`sliders-horizontal`, pressed and
  shown while open: it says the row's state), the eye, ⋯ (its menu: no Options item); its options unfold under it in
  `RowOptions`, a well a form level in from the row's start, its content at the normal inner padding, a form in it on
  the section's value column (its labels a level in). A sub-panel's fold is `Expandable` `concise`: its label muted, the
  chevron right after it, what differs after that ("2 changed", never the accent nor the chevron at the far end), its
  body a form level in. Why: options behind ⋯ › Options took two presses and sat flush with the panel; full-width accent
  folds read as a card's header (the author).
- **A row that is an item** (a listbox's option, a check, a focusable row) hovers and is picked as a tree row is: the
  control hover step, the selected fill (`aria-selected`), nothing else (no accent edge, no box); its focus ring inside
  it (`outline-offset: -2px`), whole in every list (in Chromium, by hand: `tree-focus`, `virtual-list`, `option-list`
  and `step-list.browser.ts`: outside, a scrolling list's edges cut it to its top and bottom lines); a row of facts does
  neither. Why: a list and a tree side by side read as one kind of list; each view drew its own picked row.
- **Many picked rows** (a selection, tree §1): every member takes the selected fill and nothing else; members next to
  each other are one block (no gap, no inner line: the corners square where they meet); a row lit from elsewhere (a
  hover on the canvas, a member of a selected parent) the lit step (`--msui-control-lit`: at least a step above the
  surface, nearer it than the selected fill in every theme, so a lit row and a member read apart; the pointer's hover
  keeps the hover step), never an edge; the focus a ring inside one row only, hidden after a pointer press until a key;
  the anchor unmarked. A list of many options (`OptionList`'s `selection`) draws its members the same, without the
  single choice's accent text and check. Why: per-row boxes doubled their edges where members met and fought the
  parent's edge (menus and selection M2).
- **One color in a row** (a level's color in its slot, a layer's trailing its check) is `ColorTile`
  (`components/swatches`): a 12 tile in the box an icon takes there (a slot's 16, else a control's 20), the inline
  marks' radius and the tiles' edge; a button opening its picker (`Popover`), else a mark. Why: it lines up as an icon
  does, on the slot's column or the trailing column; hand-drawn, each view gave it another size and radius. **One a
  person sets** is `ColorButton`: the tile and its picker in place, a drag across it one edit, no press in it the row's
  (its keys go on, so Undo works with the focus on it). `Transactions.field` (commands §4.8) spread on it shows a pick
  at once and puts it back when it fails: the tile then rings in the danger color, why its tip.
- **A control on a drawing** (a box's ✕ on a plot, over pixels of any color) is `OverlayButton` (`components/button`):
  an 18 px round chip, a dark fill, a light ring and a white icon whatever the theme, named (`label`, its tooltip too),
  focusable with the focus ring. The caller places it (absolutely, kept inside the drawing) beside the drawing's
  element, not in it: an `img` role makes its content presentational, and the drawing's listeners never see its press,
  which still bubbles (never stopped: the tooltip layer hides on the root's pointerdown). Why: a control drawn per plot
  read on one theme's cells and not another's, and the plot box's only ✕ sat under the scale, off the docked pane (the
  author: "quite hard to figure out how to close").
- **A row's own content** (`content`) is a size container (`msui-row-content`): what is in it drops its least needed
  parts where the column is narrow (a playback row: its name, then its position, before play is cut). Why: at a docked
  group's least (180) the row's controls ran past its edge and were clipped.

### 8.6 Content that is not there

One value says what a view, a section, a row or a part loaded late has to show, and one part draws it
(`components/content`). Why: each view had its own words and look for "not yet", "nothing" and "failed", and most said
nothing when a chunk did not load.

- **`ContentState<T>`**: `off` (`offer`: what it does or costs; `action`: turns it on), `loading` (`what`; `cancel`, an
  action, where it can be stopped), `empty` (`why`, `action`), `unavailable` (`why`: it cannot be had here), `failed`
  (`message`, `retry`, a `reload` of the page), `ready` (`value`). Plain data and actions, made by the model; no DOM.
  `empty` is an answer, `unavailable` a limit, `failed` may be tried again: a model never says one for another.
- **In a view** (`ViewContent`, no box of its own): off, empty and unavailable as `ViewEmpty`; failed as a quiet
  `ViewError` with its Retry; loading its `placeholder` or its words, shown after a moment (§5), a cancel with it. The
  content is made once and follows the value while it stays ready; made again when it comes back.
- **In a row** `contentLine`: the same words in one line, the failure and the limit named as such (no look says it
  there); nothing once ready.
- **The focus** on what goes (Retry, Turn on) passes to the first control of what comes. Why: it fell to the page.
- **A part loaded late** (`LazyPart`, over one `LoadOnce` for every place it is mounted; `lazyContent`: the state
  alone): asked for as it mounts, at once where it is there already. **A failure stays while it is tried again**, its
  Retry at work (action §5): back to "Loading…" the view jumped at each try. Mounted again, one that failed is asked
  again. A view of a shell does the same by `lazyView`. **Gone since the page was opened** (`LoadOnce.isGone`,
  `codeFailed`; `@molstar/core/util/load-module` asks the server): it says that the page was updated, with a Reload in
  the Retry's place, which could not work; where nothing tells (`isPerhapsGone`) Retry, then Reload.
- **Reload is the page's** (`components/content/page-reload.ts`): the app that owns the page gives what it does
  (`setPageReload`), and with none given no Reload is offered, the message alone says it. Why: a reload throws away what
  the page holds, which these parts do not know, and in another's page it is not theirs to offer.
- The words are the app's (`ContentWords`).

## 9. Delivery

- **Styles come with what uses them.** Each CSS file compiles into a generated module (`_generated/x.css.ts`,
  `scripts/css.mjs`) that registers its CSS when imported (`registry.ts`); a UI root (a `UiElement`, a story root)
  adopts the registered styles into its document or shadow root when it connects, the base styles (`base.ts`: the reset
  and the foundations) first. Why: a page gets exactly the styles of the components it uses, with no stylesheet to link
  in any build setup.
- **A shadow root's `@property` rules go into its document too** (`registerProperties`), a sheet of nothing else. Why: a
  browser reads them only there, and without its start value a fade or a duration is none.
- **A production build of an app squeezes the generated sheets** (`scripts/esbuild/squeezed-styles.mjs`: comments and
  spaces that mean nothing). Why: they are strings to a bundler, which minifies the code around them only.
- **`sideEffects` names what registers as it loads** (`package.json`: the generated style modules, `styles/base`), so a
  bundler drops an import nobody uses, its styles with it, and keeps a sheet nothing names. A module that calls anything
  at its top level that is not marked or known pure, or only imports such modules, is named there; a test reads the
  sources for them and builds a page (`_measure/_test/side-effects.test.mjs`). Why: one missed is a page without styles,
  in a bundler's output only.
- **Layers, lowest first**: `msui.reset`, `msui.foundations`, `msui.primitives`, `msui.components`, `msui.overrides`;
  host styles outside the layers win, but for the next.
- **A page's rules for bare elements stop at the UI's** (`reset.css`, outside the layers: `all: revert-layer` on an
  element with an `msui-` class, at the weight of one class and one element). `button { … }` or
  `input[type=range] { … }` of a page takes nothing from a control; the page's own elements inside a root keep them, the
  tokens reach every control, and a rule that names a class of the UI's with a place (`.card .msui-…`) wins. A page's
  `!important` and its heavier rules (`#side button`) still come through. Why: most pages have such a rule, and it broke
  the shape of every control in a panel; a shadow root would cut the page's fonts and tokens off too.
  - **`div {}`, `span {}` and `* {}`** too, for what bends a row: the text (font, line height, color, alignment,
    spacing), `box-sizing`, margins and paddings are taken back at the weight of two elements, on any such element of a
    root, classed or not, so one class of anybody's wins. On the root too, which hands the text styles down; its place
    and size are the page's.
  - **One's own rule for a class given to a component** (`class="mine"`): `.mine` alone loses to the first, as a page's
    `button {}` must; `.card .mine`, inline or a token (`--msui-…`) wins. The `class` prop and the README say so.
- **The reset is scoped to UI roots** (`.msui-root`, `:where` specificity, the lowest layer): host pages are untouched,
  and host styles leaking into a root are neutralised.
- **The order of the sheets never decides.** Any part may load before any other, so two rules of different sheets that
  can match one element and set one property differ in layer or specificity: what a place gives whatever is put in it is
  a default (`:where(.slot) > *`: the part's class wins) or stands over the part's class (`&& > *`, the part named:
  `.run.msui-button-button`); a value a host sets is a property the part defaults in `:where`. A check reads every pair
  of `.css` sheets (`scripts/workspace/ui-sheet-ties.mjs`, a test beside it; its header says what it cannot see). Why: a
  form's labels stood a level too far left in an app that loaded a list before its first form.
- **A class named is a class defined.** Every `msui-*` class the package's code, stories and tests name in a class
  context is defined by one of its stylesheets (`styles/_test/classes.test.ts`). Why: an undefined class draws nothing,
  silently: a secondary-text class read by ten callers once drew them all at full ink.

### 9.1 A page's start

- **`mountUi(el, content, { theme? })`** (`elements/mount.ts`) puts content in an element of a page: the styles adopted
  where it is, the theme on it (the one given, else its own, else `auto`), the theme's ground, ink and font, the tips
  (`installTooltips`). It returns what takes all of it off, the element as it was. It brings no shell, no command and no
  set of icons. Why: `render` alone draws the browser's own buttons without a word.
- **The theme is on the element itself**, though one around it has one: a host's tokens then have one place (§1). A page
  that has a theme gives it (`theme`), or writes the attribute.
- An element not in the page throws: its styles would go nowhere. An element that moves between roots is a `UiElement`.
- **Several on one element**: the latest one's theme shows; the last one gone, the element is as it was before the
  first.
- `UiElement`, `UiPart` (react §4) and `mountUi` are roots by one module (`styles/root.ts`): **a root is what is not
  inside another, or has a theme of its own**, so what floats from it is in its tokens (popover §1). Why not every one:
  a root stops the text styles around it (the reset) and has an Escape of its own (shell §4), and a part of a UI has
  neither.

## 10. Shared patterns

One pattern in `@molstar/ui` per case, used by every view that has it; a look bug is fixed here, never in a view.

- **A grouped select** (`OptionList`: a `Select` and a form's select): a group's head is a small muted capital label,
  shorter than an option, with a rule and a gap above it; its options are indented under it. Why: a head drawn like an
  option made a long list (a Color theme) hard to read. Groups start closed but the current option's and those a host
  names (`openGroups`: the few an everyday pick is in). It opens over its field, the current option on the field's text
  (`placement`); `below` keeps the field in sight, the list scrolling in the room on that side, for a field read while
  picking (the side chosen as it opens, and again only when the field moves or the window resizes, never as a search
  narrows it); `inline` is for a panel's flow. It opens with the focus on its current option (else the first), a long
  list scrolled to it, the arrows moving from it. A list of `SearchFrom` (12) options or more has a search field above
  the listbox: a character typed in the list moves the focus to it with that character (inserted at the field's
  selection, the key's default prevented; AltGr's (Ctrl+Alt) and Option's characters too; Meta with or without Alt, and
  Ctrl without Alt, are shortcuts (Meta+Alt is never AltGr); a composition's first key moves the focus only, so the
  composition lands in the field; the field's undo starts after it), the matches (by label or group) show with their
  groups open, ArrowDown enters them, Enter picks the first.
- **Cut text** (`components/cut-text/`: `CutText`, `CutLine`; `writeCutText` for elements made without JSX): one line
  that does not fit its box is cut one way, wherever it is.
  - **The rule**: after a whole word (before the comma or dash after it), then "…"; inside a text's first word only,
    never inside a character (marks, an emoji's parts). Scripts without spaces by their words (`Intl.Segmenter`);
    right-to-left text at its own end, in a page of either direction. A no-break space in the text ties two words ("12
    Å"). Why "…": a fade can look like the word's end.
  - **What trails** a name (a description, a count, a kind), in a `CutLine` after it, goes before the name is cut: a
    text that `trails` is cut after a word of its own, and where its widest word does not fit it is gone whole; anything
    else (an element, a number that would mislead cut) stays or goes whole. Gone, it leaves no "…": the name is whole.
    The caller says what trails, so what tells two names apart is in the name ("chain A 12–47", "HEM 201").
  - **By the styles alone**: `cutWords` (`styles/cut.ts`) writes the text with a soft hyphen where a cut may be and
    joiners where a line would else end, in `data-words`; the box draws it while its text overflows (its own inline
    scroll timeline, `animation-timeline: scroll(self inline)`), wrapped in one line's height,
    `hyphenate-character: "…"`. So no size is read, no resize or font listened to, and a list of any length and a
    heading cut alike; what fits is the plain text. Whole or cut it stands at the edge its host gives it (a description
    at its row's end stays there); a host that centres says `text-align: start` for it (a button's caption): a cut line
    in the middle has a gap before it. Without scroll timelines the wrapped text is drawn always, the same. Letters a
    line may end between without a space (Han, kana, Hangul, Thai) are joined one by one, not by `word-break: keep-all`:
    under it WebKit ends a line at no soft hyphen, and cuts nothing. **Its ground is the browser's cut**
    (`text-overflow: ellipsis`), and only what draws the words takes the text's ink: where a browser lacks a part of
    this (asked by `@supports`), or a page stops every animation (`* { animation: none !important }`), the text shows,
    cut inside a word. Why: a text that is not there is worse than one cut badly. Why not measured: a measure per row is
    a layout read or a canvas call per row and per resize, and wrong until the font is there.
  - **The text stays whole** in the element: a reader's, a copy's, the tip's. The drawn cut is generated content no
    reader reads. The text under it has no ink (transparent, not `opacity: 0`), so a selection and a word found in the
    page show; one past the cut does not, and none in forced colors, where the system gives transparent text its ink
    back, so there its opacity goes. The words drawn are of its first 2,000 characters.
  - **Tried in** Chrome 158 (the tests), Safari 27's engine and Firefox 163 (by hand: rows, a tree, a menu, a params
    form, the status, the log): the same words in each, by scroll timelines in all three.
  - **A text of a few lines** (a status message, status §2: `-webkit-line-clamp`) ends its last line after a whole word
    too, then "…": `wholeWords` (`components/cut-text/cut-lines.ts`) writes each word as a box, which the browser leaves
    out whole, where it cuts plain text inside a word. A word past 24 characters (an address) may be cut inside.
  - **A host's own content** (an element, words with marks in them) is taken as it is and cut by the browser, inside a
    word: text in it that should be cut as the rest is a `CutText` of its own.
- **A cut text's tip** (`tooltip.ts`, the tooltip layer's rule): words cut to fit show their whole text on hover, the
  keyboard's focus and a finger's held press, only while they are cut (a part that trails and is gone whole is cut too),
  after the group's delay, in the tooltip's look. A row's label and description (`ViewRow`, a tree's row:
  `data-tip-row`) in a card beside the view, joined by " · "; an element's own text (`data-tip-overflow`: a caption's
  value, a header's title, a selection bar's words without a press); a titled control's own words (`data-tip-part`
  inside a `data-tip`: a toolbar button's caption, past 240px, alone and away from its menu on a menu button, which has
  no title tip; a selection bar's words, whose title says what a press does) with its title, never a word twice: the
  title alone when it has every cut word, the cut words alone when they have every word of the title, else the cut
  words, " · ", the title (`titleWithCut`). The words are the element's shown text: two child elements that touch (a
  label and its words) are joined by a space, a text's own spaces kept, text beside an element run on as written. Why:
  parts laid out apart by a gap read run together ("labelwords") in one line of text. Never over a native `title` the
  element has, or that an element under the pointer inside it has (a summary's in a cut header). Why: a name is data a
  person needs whole, and a tip over text that is whole only repeats it; a native `title` shows always, ignores the
  group and is not the package's look.
  - **By the keyboard and by touch** the thing is asked, not its text: a focused row or control says the text cut in it
    (its own, its parts', a cut text's inside it), a focused container of rows nothing. A finger held 600 ms on a cut
    text, or on a control or row with one, shows it, over the text; that press then clicks nothing, and the tip stays
    until the next press, key or scroll; a drag that lifts under the finger takes it (dom §6, `onDragBegan`). One of a
    list has it beside the list by the keyboard, as rows have their card (under it, it would cover the next), and keeps
    it as the focus scrolls it into view. A press held on whole text is a press; one that opens a menu (500 ms) shows
    the menu alone, whose title has the name. Why: neither has a hover, and a name is data a person needs whole.
  - **A caption kept whole**: a toolbar button's caption can say it is never cut (`captionWhole`): no 240px bound, no
    cut and no tip for it; it takes the room the bar is given and wraps onto as many lines as it needs, its button (and
    what holds it) shrinking with that room and growing in height, never past it. Every other caption is cut at 240px.
    Why: words a person reads to act on the button (what a press agrees to) must be read whole without hover, which a
    touch screen never shows.
  - **A middle cut** (`CutMiddle`, a module of its own: a list of rows loads no measure), for the few texts whose both
    ends matter, is measured by `measureText(text, size, at)` (`styles/measure.ts`, `TypeSize`: one 2D canvas context,
    the fonts read from the type tokens of the theme root `at` sits in, `[data-msui-theme]`, once until `forgetFonts` (a
    host's layout write); widths cached per font and string, at most 2,000, the least recently used dropped first, a hit
    the most recent; headless, a per-size average advance), the longest head and tail that fit around "…", the head kept
    whole up to `keep` characters, a 2 px slack (`CutSlack`), the whole kept in a box within half of it (its box follows
    its whole text: an unconstrained box is exactly its width); the search's candidates measured once and not kept
    (`measureTextOnce`). It cuts once a settled width: its box's resizes coalesced to one a frame at most, none for a
    change within the slack, and again when a font has loaded (`forgetWidths`). Its characters are a person's
    (`charactersOf`). Its whole text stays its own and its box's width, drawn over by the cut (`data-cut`, generated
    content no reader reads): a reader hears it whole, the tip shows it whole while cut (`data-tip-overflow`, or
    `data-tip-part` in a titled host). Why measured: CSS has no middle cut, and a long name keeps both its ends (a
    file's extension, a path's leaf, a count); why drawn over: a cut written as the text would be what a reader hears
    and the tip shows; why per theme root: the tokens live there, and a theme may change them.
- **A name holds the visible words** (WCAG 2.5.3, label in name): a control whose name differs from the words it shows
  is named by both, the words whole. A toolbar or rail button with a caption (`captionName`): its title alone when it
  says the caption as shown, else the caption, ", ", the title ("12 picked, Pick"; a caption kept whole read whole); a
  title written to hold its caption reads best (the prefix is for one that does not). A control showing only a key with
  a modifier (a caption `⌘K`, `Ctrl+Shift+Z`: `keyShortcutOf`) is named by its action ("Search", "Commands": its title),
  the key its `aria-keyshortcuts` and drawn as a hint (`data-key-hint`, generated content: no text of the control's;
  none, as a menu row's key, where the only pointer is a finger: there is no keyboard to press it on; a cut hint's tip
  says its key, the tooltip reading the hint as shown words; its ink the caption's token, `--msui-text-subtle`, muted on
  a pressed button: 4.5:1 or more in every theme, §1), so the words it shows are its name's ("Theme", not "⌘T, Theme").
  A key alone (`?`, `F1`) is words: in the name. Why: a chord is pressed, not read, and a name that held it read as
  keys; a voice user says the action, and hears it named so. A `Select`'s button: its name, then the option it shows
  ("Speed 2×"), by `aria-labelledby` naming the button itself (its `aria-label`) and its label, so a label the caller
  writes is read too. Why: a person who speaks a control's visible words to press it, or hears its name while seeing it,
  met a name without them ("Pick" on a button showing "12 picked").
  - **Checked**: the views' axe helper (`testing/axe.ts`, `axeViolations`) runs axe's `label-content-name-mismatch` on
    every view it checks, never turned off by a test; an app's own axe call runs it too. In jsdom it reads text through
    a 2D canvas the helper gives it (without one the check throws, and axe files a throw as incomplete, not a violation;
    the helper reports a throw), and no `overflow: hidden` ancestor clips during the run (jsdom lays out no box, so
    every word under such an ancestor, the shell's root, would read as clipped, and the check would read no words). A
    toggle (a checkbox, a switch, a menu checkbox or radio), which axe leaves incomplete (its words perhaps its value),
    is reported as a mismatch: a toggle here says its state by `aria-checked`. Not read by the check, so by review: an
    icon-only control (an SVG, a name of its own) shows no words; text axe deems not human-readable, in the shown words
    or the name: one character that is not a digit (`?`, `×`), only symbols, punctuation or emoji (`→`, `…`), `aa` and
    `abc`. Why: names without their words passed reviews and were found only by use.
  - **No exception**: a control's shown words are in its name, a key's caption included; the helper lists none. Why: an
    exception for a caption that is a key let a control read only its keys, and the check never failed on it.
- **Small parts**: `Meter` (`components/meter`): a label muted, a bar 4px high (its track the sunken surface, its fill
  the accent) and its value in words (default the share in percent), one line a row high; `role="meter"` with
  `aria-valuenow`, `aria-valuemin`, `aria-valuemax` and `aria-valuetext`, named by its label, never a focus stop; a
  `mark` is a 1px tick (its words in the track's tip and in `aria-valuetext`), a value past its bounds is drawn past the
  end (`data-over`, `data-under`, a notch) with its fill clamped; the tick has a 1px gap of the surface each side (it
  reads on the fill). Meters one under another go in a `MeterList`: shared label, track and value columns, each meter a
  subgrid across them, so every track starts and ends on one line and the values end on one. A toolbar button holding a
  caption and a badge (`Toolbar`'s `caption` and `badge`) is one item: one Tab stop, one accessible name (the caption's
  words in it, the caption and the badge hidden from a reader), the badge on its icon's corner and the caption clear of
  it, beside or under the icon. A step's card reads at the UI's size or at reading size (`StepCard`'s `textSize`,
  playback §3). Why: each is drawn once here, so no view draws its own bar, badge or card text.
- **Submenu aim** (every menu's flyouts, `openMenu`): context-menu §2.
- **Menus under a scaled root**: a root shown scaled by a CSS transform (an app fitted to a frame) gets what floats in
  it (menus, popovers, tips) on its anchor at its scale: in the top layer, scaled from its corner by the root's box
  width over its `offsetWidth` (`scaleOf`), placed by its drawn size (popover §2). Why: a menu at the page's size was
  larger than the app around it.
- **Menus open on the press**, a drag onto a row and release runs it: context-menu §3. A row's "…" is `RowMore`
  (`components/view/row-more`): a menu button whose slot stays when the row has no menu.
- **Tooltips warm in their group**: once one has shown, the next of its group (a toolbar, a menu, the rail) shows at
  once while the pointer stays in the group, however long it rests on a gap; out of it, a short grace, then they wait
  (`tooltip.ts`).
- **A list's keys**: ↑/↓ (Home, End) move through the rows of layers, the State tree and notes; Enter opens (picks);
  Space shows or hides a row with an eye (tree §1, `onShowHide`), else picks; a right-click (Shift+F10, the menu key)
  opens the row's "…" menu. A list with a selection (`Tree`, `VirtualList`, a multi `OptionList`: selection §1): a press
  selects the row alone, Shift+press the rows from the anchor, Mod+press toggles; Shift+↑↓ (Shift+Home, Shift+End) moves
  and ranges to the row moved to; Mod+A selects every shown row; Escape clears, and with nothing selected goes on to the
  next rung; a list in a layer (a multi `OptionList`) closes on Escape and keeps the selection; a single pick's tree
  (`selectionOfOne`) takes neither Mod+A nor Escape.
- **The toast** (`StatusPill`): its time a subtle ring around its first action (Undo), about 3 s, longer for a long
  message or a costly step, held while hovered: status §1, §2.
- **Standard icons in menus**: a command menu row's picture is a monochrome glyph of the icon registry (a preset's rows
  too, `icon`), never a colored thumbnail at a row's size.
- **One icon-strip size**: a row of icon-only choices or actions (a drawing's type and Clipping's Cut: `Segmented` lg;
  Measure's kinds: `ActionToolbar` `strip`) has cells `--msui-strip-height` (a header, 32) high with `--msui-strip-icon`
  (20) icons, in a sunken well sharing its width. Why: one strip drawn small beside another large read as two kinds of
  control.
- **The eye's column**: a row's "…" is `RowMore`; a row without a menu keeps its slot empty, so the eye before it is in
  one column on every row of a list (a layer list's rows and its Extras'). **An eye** is a ghost `Button` toggle of one
  name ("Visibility of <name>": tree §2, legend §1), pressed while what it names shows, marked `data-eye`: no pressed
  fill or edge in either state, its icon (eye, eye-off) its look; hover and press as any ghost's. Why: a pressed look on
  the hidden eye said the opposite of its `aria-pressed`, and on the shown one it would fill every row's eye.
- **A tree's height**: at least five rows in a part that fits it, then it hugs its rows; a step of padding below its
  last row (tree §1).
- **A resize bar's double-click** fits its pane to its content (a band's panel, the side panel): shell §3.3.
- **Sticky search**: a view toolbar leading with a field, first in a scrolling view body (Settings' search), stays at
  the top while the content scrolls under it, on the view's surface. A layer list's search and the State tree's filter
  sit above their own scrolling trees and stay already.
