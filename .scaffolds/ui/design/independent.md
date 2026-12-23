# Independent: every part can be taken alone, and none knows an app

## Intent

An app of any domain takes one part of `@molstar/ui` (an icon, a tree, a log, a command menu, docked panels) and gets that
part, what it is made of, and nothing else. The maintainer: "things should be composable and packages/ui should be
independent library". Two tests for a part: can an app of another domain take it alone; does it know an app's words,
defaults or concepts. "No app of ours uses it" is not one of them.

## Precedents

- The reactive runtime (`dom/`): taken, a base that imports nothing above it, with every part standing on it.
- Component libraries that ship a file a part (Radix, Ark): taken, an entry a part and no barrel; not taken, a package a
  part, since one version and one copy a page is simpler to keep true.
- Editors with contributed parts (VS Code's workbench): taken, a part contributed to a core that does not name it.

## Decision

### Layers, one way

A module imports its own layer's folder, and the layers above it in this table; never one below.

| Layer | Folders | What |
|---|---|---|
| base | `keys/`, `text/`, `picture/`, `dom/`, `input/`, `icons`, `state`, `load-once`, `contribution-list`, `contribution-order` | key names and chords; how a search fits a text and a name reads as a label; a picture's size, format and crop; the DOM runtime; what the last input was; icon names; small helpers. No styles, no components |
| look | `styles/` | tokens, themes, the reset, the registry, text measured and cut, tokens for a drawing |
| parts | `components/` | a folder a part, each alone: fields without a params model, rows and headings, floating parts, lists and how a person selects in one, a drawing's chrome |
| models with views | `forms/`, `commands/`, `log/`, `history/`, `status/` | each a model without DOM and its views. Beside one another only: `status` and `history` read `log` and `commands`, `forms` reads what a command's field is (`commands/fields`); the rest none |
| frames | `stage/`, `shell/` | what lays an app out. Neither imports the other: what both draw is a part |

- What stands on a model lies with it: the params form in `forms/`, the command menu and its button in `commands/`. Why: a
  part folder that needs a model is not a part.
- A hand-over goes down as a prop: the form takes what draws a legend, the command menu what draws a command's options, the
  shell what a pane's menu holds. Why: an import is taken whether it is used or not.
- `elements/`, `react/` are doors to other hosts: they import anything, and nothing imports them.
- The order of the sheets never decides: any part may load before any other, so two sheets' rules on one element differ in
  layer or specificity. Why: a form's labels stood a level off in an app that loaded a list first.
- A lint rule holds the table. Why: a direction kept by review is lost in a month.

### No app inside

A brand, a unit, a default icon, a scope's name, an origin's word and a view's kind come from the app. The library's default is
neutral (a plain icon, no unit, the id itself). A name an app registers (an icon) carries the app's prefix, since two apps
share a page.

### One shape for what runs

```ts
/** What a button, a menu row, a status action or a footer does. */
type Action = OwnAction | CommandAction;
interface OwnAction { label; icon?; keys?; reason?; on?; danger?; run?(at?): void }   // reason: why it cannot run now; no run: it holds a menu
interface CommandAction { command: string; values?: Values; label?; icon? }       // the rest is read from the command
```

- The shape and its reader are a part (`components/action/`); the reader takes an `ActionSource` (`resolve`: the action as
  it is now, or none; `follow`: the same as it changes), which `CommandManager` is. A toolbar without commands takes no command code.
- A command's action shows its title, its icon, its key as it is now, whether it is on, and why it cannot run; a press runs
  it as the person. Why: written by hand at each place, a key edited in Help was wrong in every tip.
- An id nobody registered draws nothing, and warns once in development.

### The command core

- **What a command takes is apart from whether the menu asks.** `params` says what it takes; `ask: false` runs it at once
  with defaults and the given values. Every way in (menu, key, button, host, script) builds arguments in one place.
- **A preset** may stand by its own title alone.
- **`on(ctx)`** says a toggle's state; the menu, a toolbar and a program read the same.
- **Ranking is in tiers**: a whole word, a word's start, together, scattered; the score orders within a tier only.
- **A catalogue** (`manager.catalogue(ctx)`): id, title, sentence, arguments as data, on, reason, whether listed. An
  assistant reads one list.
- **A person's run is always reported**, whatever started it; a host's or a script's only returns its outcome.
- **A part not loaded registers stubs** (the whole definition, its run loaded later), so it is found before it loads.
- Arguments are fields (`commands/fields`); the reader of core's `ParamDefinition` is in `forms/`, given to the manager by an
  app that writes its commands with it. Why: a small app has commands without the params library.

### One drag for every field

`Slider`, `Interval`, a colour, swatches, a curve and a number share one binding: `begin`, `change`, `commit`, `cancel`. A press
begins, a release commits one step, Escape or a lost pointer cancels to the value before; the keyboard's change is a step of
its own. A field takes a unit and a "several values" state (nothing false shown; the first change sets all). A form row is one
part (`Row`, with `ChoiceRow` and `FactRow`), with a test handle, `hidden` and a note that may change.

### One floating part, one floating card

- `Floating` places menus, flyouts, tips, popovers and the anchored command menu: tied to its anchor (it follows it, and ends
  with it or its root), its root found from the anchor, a greatest width, room kept from the edges.
- `FloatingCard` is a title, fold, close and a scrolling body, in a corner or over the content; a window is one that is
  dragged. Escape closes it by the ladder. Nothing opens under a pointer that did not move (`input/rest`).

### One rule for cut text, one scroll bar

- Text that does not fit is cut after a whole word, then "…"; what trails is dropped whole before the name is cut; a name of
  one word is cut inside it. The whole is in the tip. One helper (`CutText`, `CutLine`; `styles/cut`) for
  rows, headings, tabs, status and cards, done by the styles alone, so a long list and a heading cut alike. Why "…": a fade can look like the word's end.
- `ScrollArea` is the bar of everything that scrolls, and passes the wheel on at its end where it lies in a page or a band.

### The shell is a core with parts

- **The core** is the layout as a value, the docked tree, the main area and the frame. **Parts**: `bands`, `windows`,
  `layers` (card, page, modal), `placements`, `rail`, `compact`, `dragging`. A part is a value `{ id, model?, view? }` given
  to `ShellModel` (`parts: [...]`) and drawn by `ShellView`; one not given is not loaded, and an operation that needs it
  is refused with that reason. `standardParts()` in its own entry gives them all.
- **Holds**: `shell.hold(name, change)` changes the layout for a while; `release()` gives back what it changed except what
  the person moved since. It is never saved. The crowded rule, a mode and a focus are holds.
- **Who did it**: every change of the layout says its `by` (`person`, `app`, `hold:<name>`, `restore`, `fit`: the
  shell fitting what shows), to `onChange`, once an act.
- **The main area is a frame**: strips lie around all its panes; `shell.paneRects` gives each pane's rectangle; `layer` draws
  over the whole of it.
- **A view's place is remembered** in the layout (floating or docked, its rectangle, a hidden strip's size), and a reset
  forgets it.

### A line of items

A toolbar's line is one list of items, each with its forms (full, icon, in the menu) and its priority; no fixed segments. A
tool that takes the press before the canvas is `stageTools`; Space gives the press back to the camera everywhere.

## Defaults

Rows, headings and tabs end in "…"; a tab's count stands beside its name; a press target is at least 24 px; one bar, 4 px and
6 under the pointer. A card's edge, shadow and header are the window's.

**Mock**: none: each part's story.

## Rejected alternatives

- **A package a part**: a page with two versions of the runtime breaks quietly.
- **Taking out what no app of ours uses** (tabs, the React bridge): it judges the library by two apps.
- **A context through which parts find the manager or the shell**: a part taken alone then fails at run time, not in types.

## Consequences

- The designs [shell](shell.md), [menus-and-selection](menus-and-selection.md) and [components](components.md) speak by these
  names. Struct\* and Seq\* are moved in the same change.
- Measured: what one entry loads, a menu's opening time, a long list's scroll, before and after.

## Tensions

- One part for all against each part small: a shared helper is imported by its file, never a barrel.
- A cut after a whole word against a long list that may measure nothing: the end cut is the styles' alone, only a middle
  cut is measured.

## In the specs

Written by the lanes that build it.

| Decision | Where |
|---|---|
| Every part alone, no app inside | design-only: the package's `AGENTS.md` states the rule |
| Layers, one way | design-only: the package's `AGENTS.md` states the rule, `scripts/workspace/ui-layers.mjs` holds the table |
| The order of the sheets never decides | styles › 9. Delivery |
| What a view is composed of stands without a shell | styles › 8. Shell › 8.5 Primitives |
| A search's fit and a name as a label below every part | text › 1. Matching |
| What is under the pointer, drawn over any drawing | hover-label › 1. The label |
| A corner's contributed parts, over any content | corner-stack › 1. The stack |
| A form's row and number field without a params model | field › 1. A row |
| One drag for every field | field › 3. A value and its edit |
| A text typed, one step as a drag is | field › 3. A value and its edit |
| A unit, and nothing false for several values | field › 4. A unit, several values |
| A form inside another value's edit | params › 4. A form under edit |
| A form draws a legend with what it is given | params › 1. A row's help |
| A command's options drawn by the app's form | commands › 5.3 The sentence is the editor |
| The form over values held elsewhere, as those options | params › 5. A form over values held elsewhere |
| The focus's return, the app's | status › 1. The model |
| The side a selection's menu opens on, the app's | status › 2. The views |
| Holds | shell/model › 2. The model |
| Who did it | shell/model › 2. The model |
| A pane's menu, given | shell/model › 2.1 The main area's region |
| Help's scope names, the app's | commands › 6.6 Help and changing keys |
| History's origins, the app's | history › 4. The view |
| The tests' helpers open to the workspace, unpublished | dom › Tests |
| A run's arguments, one way for every way in | commands › 2.5 The arguments: one way in |
| What a command takes, apart from whether the menu asks | commands › 2.1 How a command runs |
| A preset's title, alone | commands › 4.3 Query |
| Ranking in tiers | text › 1. Matching |
| The query's order by those tiers | commands › 4.3 Query |
| A toggle's state, on its command | commands › 2.6 A toggle's state |
| Nothing opens under a pointer that did not move | input › 1. The last input |
| An app's keys, one function | commands › 6.7 The keys of an app's root |
| Everything a program can run, as data | commands › 4.9 The catalogue |
| A part not loaded registers stubs | commands › 4.2.1 Lazy runs |
| A person's run is always told | commands › 4.10 Who is told |
| One shape for what runs | action › 1. The shape |
| What an action that names a command says and does | commands › 7. What a part shows of a command: an action |
| The app's own ids for undo and redo | history › 2. Undo and redo |
| React's own content in a part | react › 4. Views and elements |
| A row that is no item, by every way in | selection › 1. The grammar |
| One floating part, tied to its anchor | popover › 1. The contract |
| A greyed row's reason on the row | context-menu › 1. Checked rows, greyed rows |
| One floating card; a window is one that is dragged | card › 1. The card |
