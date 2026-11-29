# Params form: the specification

`ParamsForm` (`params-form.tsx`) draws a `ParamsFormModel` row by row (`params-rows.tsx`). Only the host's say over a
row's help is here; layout is the styles spec's (styles §5), the rest the code's comments.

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
