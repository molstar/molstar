# Actions: the specification

`packages/ui/core/src/components/action/`: what a part a person presses does, in one shape. Code comments cite its
sections (`action §1`).

| File        | What                                                                                                          |
| ----------- | ------------------------------------------------------------------------------------------------------------- |
| `action.ts` | `Action` (`OwnAction`, `CommandAction`), `ActionSource`, `readAction`, `actionNow`, `actionTip`, `actionKeys` |

## 1. The shape

- **An own action** (`OwnAction`): `label`, `short` (its word in an `ActionBar`, where several stand with their words;
  the `label` stays its name and its tip), `icon`, `keys`, `reason` (why it cannot run now), `on` (what it turns is on;
  undefined: no toggle), `danger`, `run(at?)` (`at`: what was pressed, to place what it opens; none: it only holds a
  menu), and how its work goes: `busy`, `progress`, `again`, `failed` (§5). Each but `danger`, `again` and `run` may be
  a state (`Live`), followed in place.
- **An action that names a command** (`CommandAction`): `command`, its `values`, `about` (which of them say what it is
  about: by them its run is known, commands §4.7), and a `label` or `icon` in place of the command's. The rest is read
  from the command. Why: written by hand at each place, a key edited in Help was wrong in every tip, and a removed
  command left its button.
- **A key is written once** (`mod+E`, `Alt+↑`, `Esc`, or a chord): `actionKeys` gives it as shown and in
  `aria-keyshortcuts`' syntax, the one place that attribute comes from. **An own action's key is only said**: who gives
  it listens for it (keys §1, `chordMatches`); a command's is run by its manager (commands §6).
- **What is the part's stays the part's**: an item adds where it goes and how it looks there (a menu's `separated`, a
  toolbar's `caption`), never a second word for these.

## 2. The source

- **`ActionSource`** reads what names a command: `resolve(action)` as it is now, for an event (it may make a lazy
  command); `follow(action, fn)` as it is and after each change, for what is shown. An app's `CommandManager` is one
  (commands §7). A part takes it as a prop, never from a context. Why: parts lie below the commands, and a part that has
  no command takes no command code (`_measure/action.ts`, and a page's modules in `_measure/_test`).
- **A command nobody registered** reads as none, and what reads as none is not drawn, by whatever draws it (`Button` for
  a part that hands it a reader, §4): never an empty button. It is said once in the console, not in production; the same
  without a source. It is asked after a microtask, as a command made when wanted is made in one.

## 3. A press

- **An own action** runs unless it has a `reason`, or is `busy` and does not take a press `again`.
- **A command's goes to its source whatever was shown**: it runs as the person, or is refused and said. Why: a `when`
  may read what no context tells of, so what is shown can be behind; and a press on a greyed button on a touch screen
  has no tip to say why. A menu's greyed row stays inert: the menu was just built, and its reason is on it.

## 4. The parts

- `Button` (`action`, `source`, `labelled`): the action's icon, words where `labelled` (or children in their place),
  name, tip, key, state and reason. **The tip** (`actionTip`) is the reason, else what the part says of it (default its
  name) with its key: "Reset (Ctrl+R)". A name where only an icon shows drops the "…" of one that asks (`actionName`).
  An empty `says` (the name is on the control) leaves the key alone to tell. An `onClick` beside an action hears the
  event before the press (a row's `stopPropagation`).
- `ActionBar` (styles §8.5): a menu's items as buttons in one line, what has no room in "…". `ColorButton`: a value's
  `busy` and `failed`, as an action says them (§5), on a color's tile.
- **Beside an action** a `Button` takes no `reason`, `pressed` or `aria-keyshortcuts` (its type): they are the action's.
- **An icon** is a name or a glyph (`IconRef`), and may come and go while the button stays (its slot hidden without
  one). A button draws it with `IconOnDemand` (styles §4.1), so it brings no set of icons: a name draws at once where
  the page has the set or registered it, else as the set loads.
- Read in a part: `readAction` in its scope gives the states to follow (none for a plain own action: nothing is made for
  it), `now()` and `press(at)`; `actionNow` for an event.

## 5. At work

**Every press is answered in the next frame, whatever its work costs**, where the person looks: in the control itself.
Why: what shows nothing is pressed again.

- **What an action says**: `busy`; `progress` (0 to 1; none: not known); `again`: a press is taken still while busy (a
  value turned back), else it is inert (`isInert`: `aria-disabled`, never `disabled`, so the focus stays; `aria-busy`);
  `failed`: why the last press did not come about, until the next (its tip and description, the danger ink).
- **Who says it**, never the part, so every part that shows an action agrees:
  - a command: its run in flight (commands §4.7, `activity`), whoever started it; `again` unless the manager would
    refuse the press as the same. A second press goes to it and is said (§3).
  - an own action that takes time: `Pending.action(key, { label, run })`, made once by the model: `busy` until the
    promise `run` returned settles, no second press meanwhile. `run` is called once the press is painted; one that needs
    the press itself (a file picker) gives no `painted`.
  - a value a person sets, on or off: `Transactions.action` (commands §4.8). A switch, an eye stand at what was asked. A
    command's own toggle shows its `on`: at what was asked where that reads the edited value.
- **The look** (`components/working`: `workingLook`, `actionWorking`): at once, the control pressed still, its words
  dimmed; after 150 ms a spinner in its icon's box, or over the words of one without an icon, so nothing moves; once
  shown for 400 ms at least, though the control takes a press as soon as the work ends (`SpinnerTiming`, one for every
  part). With `progress` the spinner is a ring filled so far. Why the wait: quick work never flashes one. It is written
  as attributes, no render: a quick edit costs its row nothing.
- **Drawn by**: `Button`, `ActionToolbar`, `Toolbar`, `ActionFooter` (both its actions), a menu's row, a rail's item, a
  prefix's row of the command menu, `Switch`, `SwitchRow` (why it failed in place of its description), a form's row (its
  edit on its way: after its label). A part's own `busy` stays for work that is no action's.
- **A menu closes on a pick**: what it changed answers; opened meanwhile, its row is at work.
- `aria-busy` is silent: the status line says it once.
