# Struct\* viewer: the specification

`@molstar/struct-viewer` (`packages/struct/viewer`): the default UI over a `StructPlugin`, composed from `@molstar/ui`'s
shell and stage. This spec is the behaviour and its reasons; code comments cite its sections (`viewer › Layout`). The
code is the truth for how. Its views' sections land with their lanes (Home, Scene, Selection, …).

| File           | What                                                                                       |
| -------------- | ------------------------------------------------------------------------------------------ |
| `spec.ts`      | `StructViewerSpec`, the parts' kinds, `DefaultStructViewerSpec` (Composition)              |
| `places.ts`    | `resolvePlaces`: overrides, the three order lists, EC-221 (Composition)                    |
| `viewer.tsx`   | `createStructViewer`, `StructViewer`: creation and disposal (Composition)                  |
| `commands.ts`  | the `view.*` commands, mounted as the `viewer` extension (Layout)                          |
| `layout.ts`    | `LayoutKeeper`: the kept layout and the panes' places (Layout)                             |
| `views.tsx`    | the default parts: the rail's tabs, the cards, the toolbar's buttons (Layout, Stage)       |
| `views/home/`  | Home: `home-model.ts`, `home-forms.ts`, `home-view.tsx` (Home)                             |
| `views/menu/`  | the command menu: `menu-model.ts`, `menu-view.tsx` (Command menu)                          |
| `stage.tsx`    | `StructStage`, `bindStage`, `toolbarGroups` (Stage)                                        |
| `status.ts`    | `statusBridge`: the plugin's runs and tasks on the status column, the busy overlay (Stage) |
| `playback.tsx` | the playback bar's host pieces (Stage › Playback)                                          |
| `ports.ts`     | `domPorts`, `frameClock`, `domMediaPort` (Ports)                                           |
| `theme.ts`     | the UI theme, the viewer's CSS (Themes)                                                    |
| `_lint/`       | the visual language's lint-able subset (Visual language › Lint)                            |

## Names

Every name a host writes is exported from the root (`src/index.ts`): `createStructViewer`, `StructViewer`,
`StructViewerOptions`, `StructViewerSpec`, `DefaultStructViewerSpec`, the parts' types (`RailTabPart`, `CardPart`,
`StagePanePart`, `ToolbarPart`, `SectionPart`, `PlaceContribution`, `PlaceOrder`, `StructViewContext`), `domPorts`, the
playback pieces, the theme's, the menu's (`CommandMenuModel`, `StructViewerMenuSpec`, `MenuPlace`, `MenuRequest`). It
imports the plugin's root, `/default` and `/commands/menu` (the menu's model, apart so a host without a menu loads none)
only (plugin › Names). Why: the viewer is a host of the plugin like any other; what it needs that the root lacks is the
plugin's to add.

- **Imports**: `@molstar/struct-plugin` (root, `/default`), `@molstar/ui` (any module), `@molstar/core`;
  `@molstar/graphics` only for the canvas host (Ports › Canvas host); never `@molstar/plugin` (lint). Why: the engine is
  the plugin's; the page's canvas is the one thing the viewer makes of it.

## Composition

- **A spec is plain data** (`StructViewerSpec`): `places` (the one list of contributions: the built-ins' parts, then a
  host's or an extension's), `tabs`, `cards`, `toolbar` (`PlaceOrder`: ids, `'...'` every entry not named, in the
  places' order, at most one), `overrides` by part id (`null` removes, an object patches), `layout`, `theme`, `splash`,
  `playback`, `stagePane`. The default is a fresh value.
- **Parts have ids** `<owner>.<kind>.<name>` (`core.tab.scene`). An id a list or an override names that no part has
  fails creation, `struct.viewer.unknown-part` / `unknown-override`, with `data.id` (EC-221), before anything is made;
  an id an override removes is skipped in a list; two parts with one id fail `struct.viewer.duplicate-part`.
- **A part's view** is a `ViewRenderer<StructViewContext>`: the shell's context with `plugin` and `viewer`. Every view
  reads the plugin's models and runs its commands; none reaches the engine.
- **Creation** (`createStructViewer(plugin, element, spec?, options?)`, after the plugin is made): resolve the places;
  the shell, the stage and the status models; the kept layout read; the parts registered with the shell; the `view.*`
  commands mounted on the plugin; the stage bound to the plugin's models; the page rendered into `element` (its root
  `[data-struct-viewer]`, a UI root); Home at start when nothing is loaded and not embedded; the canvas attached when
  `options.canvasHost` is given and the plugin has no view. **Disposal** runs it backwards, writing the pending layout
  first. A creation that fails half way disposes what it made, then rejects (EC-241).
- **One viewer a plugin**: a second fails creation, `struct.viewer.plugin-taken` (its `view.*` and its layout store are
  the first's).
- **Over any plugin**: a toolbar part whose `command` is not composed is not made; the minimal plugin gets the shell
  with what it has.

## Layout

- **The shell is `@molstar/ui`'s** (`ShellModel`, `ShellView`): the right group docked beside the stage, the rail its
  strip (head: Home; strip: the work; foot: History, Settings, Help; the Theme item under the foot), cards in the
  panel's place, compact below `layout.compactBelowPx` (720) of the viewer's own width, embedded by `layout.mode` only.
  A tab's `dock` is its part of the rail; its order the `tabs` list's.
- **Moving between views is a command** (`view.open`, `view.show-section`, `view.back`, `view.close`, `view.pop-out`,
  `view.dock`, `view.expand`, `view.fullscreen`, `view.reset-layout`, `view.show-tabs`, `view.next-theme`; effect
  `view`, never a step). They are the page's: the viewer mounts them on its plugin as the `viewer` extension and removes
  them with itself, so a headless plugin has none. A view is named by its part id or its last segment (`scene`); an
  unknown one fails `struct.viewer.unknown-view`, one several parts end in `struct.viewer.ambiguous-view` naming them.
  Why: a host's rail, a key and ours do the same.
- **Stage panes** (`stage-pane` parts, `panes.tsx`, F-SHELL-17): a card in the panel's place (persistent) or a window
  over the canvas. `view.open` opens one where the person left it (the kept place: floating stays floating), else at
  `stagePane.open`; `view.pop-out` floats it at its kept box, else at the stage's top right, `stagePane.floating` (420 ×
  480, 12 px in); `view.dock` puts it back; `view.close` closes it. The title bar: Pop out and Back to the panel
  (docked; Back closes the pane, the panel shows), Dock (floating). One open pane shows its title only; two or more a
  `Segmented` of their names over the body (never a second tab strip), switching keeps the others open, the list emptied
  when none shows. Not a pane: `struct.viewer.not-a-pane`. `view.reset-layout` forgets every kept place.
- **The rail's corner** (`rail-item` parts): an item with `corner` is the rail's last button in the shell's bottom-right
  corner, kept when the rail runs short: the command menu's place (`core.rail.commands`, Command menu); other items sit
  under the foot (the Theme item's place).
- **The kept layout** (`LayoutKeeper`): the shell's `save()` and each pane's place (docked or floating, its box) in the
  plugin's `layout` store, written by `settings.set` 150 ms after the last change; read back at creation (restored
  before the parts register, so they land where the person left them). Embedded keeps nothing (F-SHELL-10). Never in a
  session or a snapshot.

## Stage

- **The stage is `@molstar/ui`'s** (`Stage`, `StageModel`): the canvas (`[data-struct-canvas]`, the canvas host's) and
  the chrome over it in the canvas's ink. `bindStage`: empty while the scene has no root, busy while a task runs, the
  background (the shown one over the look's), the hover's lines; the same hover again writes nothing (the hover path
  allocates nothing new).
- **The toolbar** (`canvas-toolbar` parts): blocks by `group` in the parts' order, `more` (or `where: 'more'`) under one
  More button; shown once something is loaded; folded to one button below `layout.cornerRowBelowPx` (560) of the stage's
  width. The default pill: Select (its level as a badge and menu), Reset camera (Orient), Expand (Fullscreen, greyed
  with the page's reason), Canvas settings, More: Export.
- **The bottom row** (`StageModel.row`): the selection bar's and the trajectory chip's slots, the newest nearest the
  toolbar; none built in yet. `@molstar/ui`'s `StatusChips` are not used: the stage's chips are these slots. The status
  line is one, unscoped: the stage is one pane (a pane's status scope comes with split stages).
- **Status** (`statusBridge`, F-SHELL-11): a finished commit or output with a message (Undo on a commit), an undo
  (Redo), a redo (Undo), a failure (Retry when it failed, Show: the Log), a refusal (a warning), a cancelled run
  ("Cancelled … · nothing changed"); the viewer's own `view.*` succeed silently, their failures show. Running root tasks
  past `config.reporting.tasks.showAfterMs`, with progress and Cancel (`plugin.models.tasks.cancel`). The busy overlay
  (F-SHELL-12): the export's tiles, its Cancel the running root task's, following the task list.
- **Playback** (`viewerSpec.playback`): `StoryPlaybackBar` in the stage's top-left corner while the place is `stage`
  (`auto` with the Story card closed) and the story has two steps or an animation; the fold kept in the `layout` store
  (`playback.expanded`); under reduced motion a step's animation waits for its play unless `autoplayReducedMotion`.

## Command menu

`views/menu/`: `@molstar/ui`'s `CommandMenu` (commands §5) over `plugin.commands`. `CommandMenuModel` holds everything,
with no DOM; `CommandMenuLayer` draws it in the stage's overlays, the menu's view a chunk loaded at the first open
(`loadCommandMenu`; a failed load closes the menu, the next open tries again). Why: the app's start carries the model
only (the view measured 42 kB minified).

- **Centred over the stage wherever it is opened from** (F-CMD-1, `viewerSpec.menu.placement`: `centred`; `anchored`
  opens it under its button, locked to its group): the rail's corner item (`core.rail.commands`, its key as caption),
  mod+K (`view.open-commands`, effect `view`: a key, the rail and a host open it the same way; no args toggles it), a
  family's button at its group (`viewer.menu.open({ group })`: Preset, Styles), a row's menu on one command
  (`open({ command, values })`: its sentence is the menu, Esc closes it, EC-7). Why the stage: the canvas stays live for
  previews, and a menu anchored to its button ends up too small.
- **The plugin's menu model** (`createStructMenu`, plugin › Commands › Menu), made with the viewer and released with it:
  the formats port (`target`), the groups shown from `viewerSpec.menu.groupMin` (3: a group of fewer lists under its
  area; a group the plugin does not show opens the menu at the top), the parts' prefixes, the commands' own forms
  (`viewerSpec.menu.forms`, by command id).
- **Open where it lives** (F-CMD-6, ⌥↵): `viewerSpec.menu.places` by command id (`{ view, section?, title }`; default
  `export.image` → the export card), given to the menu as `openIn`; it runs `view.open`. Why the spec's: a Struct\*
  command's definition holds no view (plugin › Commands).
- **Its rules are ui's and the plugin's**: Recent, groups, search, the sentence with the target's completions (a
  `TargetInput` param reads as the `target` format, plugin › Commands), the own form or the Options fold, Run, prefixes,
  the Select group's shared mode. Nothing loaded: the commands that need a loaded structure greyed "Nothing is loaded."
  (EC-6, `struct.command.nothing-loaded`); a failed run keeps the sentence with its error, the caret at the field it
  names (EC-8); a target in two structures, run as typed, fails on its field naming them (`struct.target.ambiguous`).
- **Own forms** (`views/menu/forms.tsx`, `viewerSpec.menu.forms`' default, `@molstar/ui` commands §5.4): Show as
  (`representation.set`) with its type strip, Color by (`representation.color-by`) with the plugin's themes by category,
  each `Choices` two columns narrow and four from 360 px; each draws its field's choices and writes through the
  invocation. What they replace of v5's controls stays whole: the type's and the theme's every param are the commands'
  `params` groups, in the Options fold (EC-2).
- **Opened while open**: the menu goes first, then opens where asked (the view closes the invocation it showed).
- **Keys**: the viewer's root forwards a keydown to `plugin.commands.handleKey` (the plugin's key input); a key it took
  is prevented (mod+S, mod+O, mod+K never reach the browser); a ⌘/Ctrl chord a text field acts on itself (undo, redo,
  select all, the clipboard) in a text field is the field's, never run on the scene. While the menu is open its keys are
  its own, but the menu's key (mod+K) closes it. Only the focused viewer reacts (EC-240). The rail's corner item runs
  `view.open-commands`, as the key does.
- **Narrow**: the menu takes its container's whole width when the container is narrower than it (ui's).

## Home

`views/home/` (the `core.tab.home` part): the rail's head. `HomeModel` holds everything, with no DOM (tested in Node);
the view draws it.

- **The session line** (F-HOME-1): while the scene has roots, one line from `models.scene`: "1CBS · 1,213 atoms", "2
  structures · N atoms" (atoms from `scene.facts`, left out while a count is pending), "· N more" for roots that are not
  structures; none when empty (the wells are the empty state). **Clear** beside it runs
  `session.clear { confirm: true }` as the person's: no dialog, the status line's Undo brings it back. Why: the plugin
  has no `models.session.summary` yet (its design says it will), so Home reads the scene; the line moves there with it.
- **The wells** (F-LOAD-9): one per `models.loadActions` entry, in its order, the first open, each titled by its action
  with its description muted. MolViewSpec and SeqViewSpec are formats of the file wells, not wells. A well's form is a
  `ParamsFormModel` drawn by `ParamsForm`: its first params, then the form's own groups (Provider, Options), never a
  sub-fold of Home's. The six built-ins' params are `home-forms.ts` (read from the plugin: the sources of
  `config.data.entries`, the servers its templates name, the representation presets, the registered formats, the density
  sources); an extension's action takes its command's own params. A well is made again only when the formats it lists
  change, keeping what was typed. Extensions' own sections go in the `home-import` slot, under the wells.
- **Running** a well: the check on what is typed first (`check`): a failure stays at its field (`form.setError`, one
  line under it, `aria-invalid`), nothing runs and nothing is posted, typing clears it (visual-language B9); then the
  command as the person's (`origin: 'person'`), the well's button busy. A failed or cancelled load is the status line's
  (Retry, the hint), the form keeps its values (EC-51). Why: one place for failures, and a field check is about the
  field.
- **An entry loaded already** (EC-50): the load skips it and the status line says so with **Load a copy**, which runs
  the same command with `copy: true` (`statusBridge`: any load result whose `skipped` says "loaded already").
- **Open files**: the form's `PD.FileList` is the picker and a drop target (`dropTarget`, `@molstar/ui/dom`): choosing
  or dropping files runs `data.load-files` at once, all of them one call and one step (F-LOAD-4), with the well's
  Options (format, label, assembly); the field is empty again. A drop on the well takes the files and prevents its
  default, so the shell's whole-area drop does not load them twice. A file that is not read is the status line's, with
  the known formats (EC-52). Why at once: choosing is the action; a second Open press is a step for nothing.
- **Scene after a load** (F-HOME-3): a `loaded` event of origin `person` that made something, while Home is the active
  tab of its group, opens Scene (`view.open scene`). Not for a no-op, another origin, or when the person went elsewhere.
- **Home at start** (F-HOME-2): the viewer opens it when nothing is loaded and the layout is not embedded (Composition).
  The first well's first field takes the focus then, so opening an entry is two steps.
- **The footer** "Search every command ⌘K" runs the `core.rail.commands` rail item; none composed, no footer.
- **Look**: every well shows its action's title whole (`Expandable` `fixedTitle`), the description after it muted and
  ending in an ellipsis when room is short; Clear is a row state (visible whenever it exists, not on hover); the heading
  is the glass wordmark (`RailTabPart.heading`); Open files' title carries the readable formats as its tooltip. A well
  the person folded or opened stays so when a well is made again; a well's id includes its action's occurrence.
- **Load a copy** also when other ids committed: beside Undo, loading only the skipped ids.
- **The annotation offer** (F-LOAD-12) is not drawn: it waits for slice-3's annotation extensions behind
  `config.annotations.offer`; no line until then.
- **Narrow**: the shell's sheet; Home keeps its parts.

## Ports

`domPorts()`: the frame clock and the DOM's media port, as `createStructPlugin`'s options; the app adds its persistence
key (and its storage, with the settings lane).

### Canvas host

`domCanvasHost(container)` (`dom-canvas-host.ts`): what `plugin.attachCanvas` takes on a page; the viewer gives it the
stage's `[data-struct-canvas]` (`StructViewerOptions.canvasHost`), at creation, before a host loads (plugin › Lifetime
allows either; at creation the first load draws with no attach after it). `create` puts a canvas filling the container,
makes the graphics context on the first of the default backends (its own asset manager reads only the graphics layer's
files; every location a person or a file names goes through the plugin's assets port and its read policy), then
`Canvas3D`; it resizes with the container (a `ResizeObserver`) and with the device pixel ratio (a media query on the
current ratio, made again at each change). A create that fails half way disposes what it made (the context, the canvas)
before it rejects; `dispose` (the plugin's detach) disconnects the observer, removes the listener, disposes `Canvas3D`
and the context and removes the canvas. Why in the viewer: it is the page's, and `@molstar/graphics` is the viewer's
only for it (Names).

## Themes

- **The UI theme** (F-THEME-1): `auto`, `light`, `dark`, `blue`, `contrast` (`@molstar/ui`'s tokens) on the root's
  `data-msui-theme`; the spec's until the person picks one (the rail's Theme menu, `view.next-theme`), then kept in the
  `layout` store (`theme`). The canvas is not themed: its chrome follows its own color (F-SHELL-14).
- **Isolation** (F-THEME-2): the viewer's CSS (`ViewerCss`) is in `@molstar/ui`'s cascade layers (`msui.components`),
  every rule under `[data-struct-viewer]`; registered with the UI's styles and adopted by the document or shadow root
  the viewer is connected in, when it is (a hidden `struct-viewer-styles` element), never as a `<style>` in the host's
  tree. Why: a host's unlayered styles win, and another Mol\* UI on the page is untouched.

## Visual language

A view composes `@molstar/ui`'s components and tokens; its own styling is layout only (a display, a gap from a token, a
fixed region's width), never a control's or a row's look, the accent or a color outside data. Why: one look for every
Mol\* UI, restyled by the tokens, dark and contrast for free.

### Lint

`_lint/visual-language.mjs` over the viewer's `src` and the Storybook's built-viewer stories (`_stories/viewer/`; tests
left out; comments not read): no `<input>`, `<select>`, `<textarea>`, `<button>` in JSX nor made by
`document.createElement`; no inline style setting `border*`, `background*`, `box-shadow`, `outline*`, `padding*`,
`margin*`, `font*`, `color`, in any form (a string or a template over lines, `style={{ … }}`, `el.style.*`, `cssText`,
`setProperty`); no `--msui-accent`; no hex, `rgb()` or `hsl()` in an inline style. A line opts out with
`// visual-language-ignore: <why>` on the line before (a data color). Run by a quick test and by `pnpm lint`.

## The app

`apps/struct-viewer`: `compose.ts` is the composition root (`appPluginSpec`: `DefaultStructPluginSpec()`; `appPorts`:
`domPorts()` and `persistKey: 'struct-viewer'`; `appViewerSpec`: the default viewer spec, embedded by `?embedded=1`
only; `composeApp`), `url.ts` the URL (F-URL-1: after ready, in the fixed order, origin `url`; so far `?pdb=` ids),
`index.ts` the page (`window.molstar`). The app holds no feature: what it does, a host does with the same calls.
Measured at its first build: the start (entry and its static chunks) 4,376,997 B, 1,360,790 B gzipped; the viewer's own
share 19.8 kB minified.
