# Actions: the specification

`packages/ui/core/src/components/action/`: what a part a person presses does, in one shape. Code comments cite its
sections (`action §1`).

| File        | What                                                                                                          |
| ----------- | ------------------------------------------------------------------------------------------------------------- |
| `action.ts` | `Action` (`OwnAction`, `CommandAction`), `ActionSource`, `readAction`, `actionNow`, `actionTip`, `actionKeys` |

## 1. The shape

- **An own action** (`OwnAction`): `label`, `icon`, `keys`, `reason` (why it cannot run now), `on` (what it turns is on;
  undefined: no toggle), `danger`, `run(at?)` (`at`: what was pressed, to place what it opens; none: it only holds a
  menu). Each but `danger` and `run` may be a state (`Live`), followed in place.
- **An action that names a command** (`CommandAction`): `command`, its `values`, and a `label` or `icon` in place of the
  command's. The rest is read from the command. Why: written by hand at each place, a key edited in Help was wrong in
  every tip, and a removed command left its button.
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

- **An own action** runs unless it has a `reason`.
- **A command's goes to its source whatever was shown**: it runs as the person, or is refused and said. Why: a `when`
  may read what no context tells of, so what is shown can be behind; and a press on a greyed button on a touch screen
  has no tip to say why. A menu's greyed row stays inert: the menu was just built, and its reason is on it.

## 4. The parts

- `Button` (`action`, `source`, `labelled`): the action's icon, words where `labelled` (or children in their place),
  name, tip, key, state and reason. **The tip** (`actionTip`) is the reason, else what the part says of it (default its
  name) with its key: "Reset (Ctrl+R)". A name where only an icon shows drops the "…" of one that asks (`actionName`).
  An empty `says` (the name is on the control) leaves the key alone to tell. An `onClick` beside an action hears the
  event before the press (a row's `stopPropagation`).
- **Beside an action** a `Button` takes no `reason`, `pressed` or `aria-keyshortcuts` (its type): they are the action's.
- **An icon** is a name or a glyph (`IconRef`), and may come and go while the button stays (its slot hidden without
  one). A button draws it with `IconOnDemand` (styles §4.1), so it brings no set of icons: a name draws at once where
  the page has the set or registered it, else as the set loads.
- Read in a part: `readAction` in its scope gives the states to follow (none for a plain own action: nothing is made for
  it), `now()` and `press(at)`; `actionNow` for an event.
