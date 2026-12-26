# Params form: the specification

`ParamsForm` (`params-form.tsx`) draws a `ParamsFormModel` row by row (`params-rows.tsx`). The host's say over a row's
help, a row's control and the multi-select's checklist are here; layout is the styles spec's (styles §5), a row and a
number field without a params model are the field spec's (field §1, §2), the rest the code's comments.

## 1. A row's help

- **Its own**: a param's `help(value)` when it has one (a color theme: the chosen theme's description and legend), else
  its `description` and `legend` (`helpOf`, `help.tsx`). With help, the label's text is underlined dotted and a ?
  follows it; either opens the help under the row.
- **The host's, over its own** (`ParamsForm`'s `help`, `FormOptions.help`): `(path, param)` (path `group/name`) returns
  a `HostHelp`, a function of the row's value as a state giving a state of `ParamHelp`, or none to keep the param's own.
  A state, so the host follows what else it reads (the data drawn), not only the value. Why: the engine's help knows the
  theme, not what the host draws (a legend over what one layer draws, an app's viewer).
- **A legend is drawn by what the form is given** (`legend`: `LegendView` of `components/legend/color-legend`, or the
  app's own): without it a help shows no legend, and a help of a legend alone is none. Why: most forms hold no theme,
  and a form's start then carries no legend.
- **`ParamHelp`**: `description`, `legend` (a Mol\* table or scale, a table's entries on the form's two columns), and
  `more`: the host's controls under them (a "Show on canvas" button), drawn while the help is open. A help with none of
  the three is none (no ?). Two helps are the same when the three are (the legend by value, `more` by identity): a host
  keeps `more` one function for the row's life, so an unchanged help draws nothing again.

## 2. A row's control

- **A choice is a select, a boolean a switch** (styles §5, when a strip fits): `PD.Select` and a mapped param's choice a
  select in the value column (`SelectRow`), whatever their count; `PD.Boolean` a switch (`Toggle`); a mapped param of
  exactly `on` and `off` a switch with its settings behind a sliders button (`OnOffControl`). Never a strip: a form's
  field is set, not flipped, and a strip of long names wraps where a select stays one line. A host wanting a strip for a
  mode draws it itself, outside the form, by the rule (`segmentedFits`), or as an editor (`ParamsEditors`).
- **A group switched by its boolean is one switch row** (`PD.Group`'s `switchedBy`, `SwitchControl`): the on/off mapped
  param's shape, at any depth: the group's label and the boolean's switch on one row (the switch's name the label), its
  other params behind the sliders button while on (`aria-expanded`), essentials first and the rest under Advanced as any
  group's (`paramSections`: with none essential, all of them and no Advanced); off, no button and no rows. The switch
  writes only the boolean: the other values are kept, so the value keeps its shape (a saved value, a session load as
  before). A search finds its rows only while it is on. Turned off while the focus is on its sliders button or in its
  rows (a command, an undo), the focus goes to its switch (dom §7); the on/off mapped row the same. Why: a group with an
  on/off boolean laid out flat shows every row while it means nothing, and each row needs a reason it is off.
- **The rows are `Row`'s** (`components/field`, field §1), a number the field's (field §2): on one pair of columns with
  an app's own rows beside them.
- **A vector's fields** each show their axis (`labels.axis(undefined, axis)`: x, y, z) inside the field, muted, at its
  start, the value past the axis's measured width (an app's longer words get their room; `aria-hidden`: the name stays
  the row's label and the axis, "Position x"), and no tip repeats it. Why: three bare numbers under a wrapped label do
  not say which is which, and a tip on each covered the next row.
- **An emptied number row**: a form keeps the old value unless given `clearToDefault`: an emptied number row then goes
  back to its param's default as Use default puts it (`ParamsFormModel.useDefault`, one edit, one undo); a number of
  several (a vector's, an interval's, a matrix's) keeps its own, as the default is the whole row's.
- **A choice that cannot be picked now is listed greyed with why** (`ParamsFormModel.disableChoices`, by value; the
  `Select`'s `disabled`): the reason under its label, never in it, its description and tooltip; a press picks nothing,
  the arrows skip it, and a press leaves the focus where it was; with none to pick the list itself takes the focus; it
  follows a change while open. One that cannot apply here at all is left out (`choiceWhen`). The form's only: `set`,
  `load`, a command or a session still take such a value (the command checks it). Why: a label with a reason in it reads
  as another choice, and a reason seen is a step the person can take (video export's Story: add a step).
- **A row's note** (`ParamsFormModel.note`): one line under the row saying where its value is now (its code loading, or
  that it could not be), a polite status, the controls as they are; it takes its room after 300 ms. Why: a value whose
  drawing loads is set already, so its row is neither disabled nor in error, and a quick load must not move the rows.

- **A text field commits on `change`** (blur; Enter in one line), a number's too (field §2): what is typed before is a
  draft. **A draft owns Escape**: it puts the committed value back and keeps the focus, the field claiming the key while
  the draft is open (`data-msui-escape="own"`, shell §4), so an overlay or the Escape ladder waits for the next one;
  with no draft Escape is not the field's (the ladder hears it); mid-composition it is the IME's. The field's own
  listener (not the runtime's delegated one) takes it, so no listener between the field and the document (an app's
  Escape order on its root) hears it: one Escape does one thing. Why: an Escape backs out one layer, and a draft is the
  nearest (an Escape kept the typed text and the focus, and nothing backed out).

## 3. A multi-select: the checklist

- **Its dialog is lazy** (`multi-select-dialog.tsx`, a dynamic import at the first open; `MultiSelectRow` keeps the row
  and its summary): a form's start carries no checklist, search or scroll area. Why: the drawings field put the dialog
  in the viewer's start chunk.
- **Closed, its field says what is chosen** (`checklistSummary`, `checklist.ts`): none, the param's `emptyValue` (a host
  for which none means every one says so: "All styles"), else the form's None; every one of two or more, the form's
  `everyChosen` (All; a host gives its own through `ParamsForm`'s `labels`: "All styles"); one or two, their names
  ("Outline, Dots & Lines"); more, `someOf` ("3 of 7"). Values outside the options are counted after (`others`: "3 of
  7 + 1 other"), and every option is then not all. Names, never ids. No word is built from the row's label (it is beside
  the field, and a label is no plural: "All include"). Why a count past two: a field a column wide cuts a third name
  off.
- **Opened, a small dialog under the field** (`aria-haspopup="dialog"`, `role="dialog"` named by the label; not over it:
  the summary stays seen as the picks change): a search past `ChecklistSearchPast` (5) options (Search; by label, case
  aside; what it leaves is hidden, the picks kept), All and None (two buttons, named Select all and Select none: each
  sets every choice that can be picked, never on an arrow key), then the options as a listbox (`aria-multiselectable`),
  each a toggle (`aria-selected`), the list staying open.
- **The keyboard**: the focus moves in as it shows (the search, else the first option that can be picked); ArrowDown
  from the search or the buttons reaches the options, the arrows move between them (Home, End), ArrowUp from the first
  back to the search; the options are one Tab stop (the one focused). Tab and Shift+Tab move through the search, the
  buttons and the list; past either end the dialog closes and the Tab goes on from the field. Escape (after the search's
  own, which clears its text) and a press outside close it (popover/dismiss.ts), the focus back on the field.
- **A choice that cannot be picked now** (`disableChoices`, as a select's, §2): listed greyed with why under its label
  and as its tooltip; a press, All and None leave it as it is, the arrows skip it.
- Why one field: every list of drawings (a layer's types, what a cut goes through) is picked the same way, at any count.
- **One edit from open to close**: the dialog's choices are one transaction (§4), judged at close (commands §4.8): None
  mid-choice is allowed and shown; an empty set a host refuses (its `validate`) is refused at close with the reason
  under the field, and the field rolls back. Why: a choice is several clicks, and judging each refused the way to a
  valid end.

## 4. A form under edit

- **A form is its subject's, made once and loaded in place** (`load`): the parts equal to the current ones keep their
  identity (`keepSame`), so a row is told only when its own value changed, and the control under a drag is the same
  element before, during and after. Nothing that holds a control is keyed or shown by a value the control edits. Why: a
  `For` renders a new value under a kept key anew (dom §5): a form remade per read-back remounted the slider.
- **`transactions`** (`ParamsFormOptions`): `begin(path)` opens the area's transaction on the value at a path. With it
  the form opens one per path at a press (`begin`, `commit`, `cancel`), a set without a press is a one-shot one, and
  **`load` leaves a held path alone** (open or committing) and loads the rest; a rollback shows the authoritative value
  at the path, a failure is the field's error (cleared by its next edit); a settle keeps what was sent (the read-back is
  the owner's next `load`, which may land late: an async read), except a write from elsewhere that the owner loaded
  while the row was held (neither the press's base nor one of its sends), shown at the release while the row still shows
  the transaction's value. Why: settling to `committed` reverted a row whose owner reads after the step. Without it,
  `onChange` as before, the hold still kept from press to release. A press whose transaction ended before its release (a
  send refused, Undo) ignores the rest of its sets until the release: a drag's later frames are never edits of their
  own. A released edit not ended is said on its row (`sending(path)`; action §5). Why per path: EC-42's hold of a whole
  form froze the rows beside the one dragged.

- **Without `transactions`** a cancel tells `onChange` the value before the press, or what the owner loaded from
  elsewhere since; a load after the press's last value is shown at its release. Why: the form says what its owner has.
- **A form inside a value's edit** (`gesture`: a list item's form, in its list's row): its presses are that edit's, so a
  slider in an item is one step of the list.
- **What is slow to make follows its slider all the same**: a live transaction has one send in flight and the latest
  value next, never a queue; what makes much again waits in its `send` until the drag rests. No form option for it.

## 5. A form over values held elsewhere

- **`OptionsForm`** (`options-form.tsx`): params, their `values` as a state and `set(name, value)`; an edit goes to
  `set`, a value changed elsewhere loads in place, its own edit coming back does not. It draws the command menu's
  Options fold (`CommandMenu`'s `options`, commands §5.3). Why here: the menu imports no form, and an app whose commands
  take a field or two loads none.

## 6. Core's params and a command's fields

- **One translation, a module each way** (`forms/param-fields.ts`, `forms/form-params.ts`: a host without a form loads
  the first only): `paramField`, `paramFields` read params as the fields of the command layer (commands §2.7),
  `formParams` gives a form what it draws of a command's `params`, a field as the param of its kind. What a type of
  core's is (a list of colors, a reference, a script, a file: how it is checked and given) is said there as `custom`
  fields. Why there: `forms/` stands on core's params anyway; a command does not.
- A group's fields and a mapped param's cases are read when asked for. Why: a representation's params hold hundreds.
- `OptionsForm` takes either, so a command of plain fields has its Options fold drawn by the same form.
