# Params form: the specification

`ParamsForm` (`params-form.tsx`) draws a `ParamsFormModel` row by row (`params-rows.tsx`). The host's say over a row's
help, a row's control and the multi-select's checklist are here; layout is the styles spec's (styles §5), the rest the
code's comments.

## 1. A row's help

- **Its own**: a param's `help(value)` when it has one (a color theme: the chosen theme's description and legend), else
  its `description` and `legend` (`helpOf`, `help.tsx`). With help, the label's text is underlined dotted and a ?
  follows it; either opens the help under the row.
- **The host's, over its own** (`ParamsForm`'s `help`, `FormOptions.help`): `(path, param)` (path `group/name`) returns
  a `HostHelp`, a function of the row's value as a state giving a state of `ParamHelp`, or none to keep the param's own.
  A state, so the host follows what else it reads (the data drawn), not only the value. Why: the engine's help knows the
  theme, not what the host draws (a legend over what one representation draws, Struct*'s viewer).
- **`ParamHelp`**: `description`, `legend` (a Mol\* table or scale, drawn two entries to a line), and `more`: the host's
  controls under them (a "Show on canvas" button), drawn while the help is open. A help with none of the three is none
  (no ?). Two helps are the same when the three are (the legend by value, `more` by identity): a host keeps `more` one
  function for the row's life, so an unchanged help draws nothing again.

## 2. A row's control

- **A choice is a select, a boolean a switch** (styles §5, when a strip fits): `PD.Select` and a mapped param's choice a
  select in the value column (`SelectRow`), whatever their count; `PD.Boolean` a switch (`Toggle`); a mapped param of
  exactly `on` and `off` a switch with its settings behind a sliders button (`OnOffControl`). Never a strip: a form's
  field is set, not flipped, and a strip of long names wraps where a select stays one line. A host wanting a strip for a
  mode draws it itself, outside the form, by the rule (`segmentedFits`), or as an editor (`ParamsEditors`).
- **A choice that cannot be picked now is listed greyed with why** (`ParamsFormModel.disableChoices`, by value; the
  `Select`'s `disabled`): the reason under its label, never in it, its description and tooltip; a press picks nothing,
  the arrows skip it, and a press leaves the focus where it was; with none to pick the list itself takes the focus; it
  follows a change while open. One that cannot apply here at all is left out (`choiceWhen`). The form's only: `set`,
  `load`, a command or a session still take such a value (the command checks it). Why: a label with a reason in it reads
  as another choice, and a reason seen is a step the person can take (video export's Story: add a step).

## 3. A multi-select: the checklist

- **Closed, its field says what is chosen** (`checklistSummary`, `checklist.ts`): none, the param's `emptyValue` (a host
  for which none means every one says so: "All representations"), else the form's None; every one of two or more,
  `allOf(label)` ("All representations"); one or two, their names ("Cartoon, Ball & Stick"); more, `someOf` ("3 of 7").
  Names, never ids: an option is shown by its label. Why a count past two: a field a column wide cuts a third name off.
- **Opened, a checklist under the field** (not over it: its summary stays seen as the picks change): All and None first
  (a `Segmented` strip, the sequence's chain picker's; the one in effect marked, neither between), a search past
  `ChecklistSearchPast` (5) options (by label, case aside; what it leaves is hidden, the picks kept), then the options,
  each a toggle (`aria-selected`), the list staying open. It closes by the shared rule (popover/dismiss.ts: a press
  outside, Escape); Tab moves through its head and options (`tab: false`: it is a small dialog, not a menu). Why one
  field: every list of representations (a layer's types, what a cut goes through) is picked the same way, at any count.
