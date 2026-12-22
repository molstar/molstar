# Field: the specification

`packages/ui/core/src/components/field/`: a form's row and its number field without a params model, so an app's own form
is drawn as a generated one. Layout is the styles spec's (styles §5). Code comments cite its sections (`field §1`).

| File               | What                                                                                              |
| ------------------ | ------------------------------------------------------------------------------------------------- |
| `row.tsx`          | `Row`, `FormGroup`, `FormGroupSection`, `describeBy` (§1)                                         |
| `number-field.tsx` | `NumberField` (§2)                                                                                |
| `number-input.tsx` | `NumberInput` and its numbers: `parseNumber`, `holdNumber`, `formatNumber`, `frameInput` (§2)     |
| `field-binding.ts` | `FieldBinding`, `FieldGesture`, `within`, `keyBinding`: a field's value and its edit's phase (§3) |
| `field.module.css` | the form's columns, rows, labels and fields, one sheet for these and `ParamsForm`                 |

## 1. A row

- **An app's own rows among a form's** (`Row`, in a `FormGroup` or its section): on the forms' columns and inset, so
  their labels, values and lines are one with the generated rows', side by side and stacked. **A line under a row** (its
  error, why it is disabled, an own row's `note`) is under its value: on the value column, or from the row's start where
  the value goes under its label; a `note` describes its row's controls (`aria-describedby`), as a reason does. Why: a
  line a column off reads as another row's, and one beside the value takes the value's width.
- **An own row's end** (`Row`'s `end`: a reset, an option's toggle): after its value, at the value column's end, never
  shrunk; the note still under the value and describing the end's controls too. Why: a value with a trailing control
  otherwise needed the app's own row, off the form's columns.
- **A row that wraps**: a row whose control holds three number fields (`data-wide` on the control: a vector's; an
  interval's pair and a slider are narrow enough to stay) is beside its label while the form is 300 px or more, under
  it, the label whole (no cap, never cut before it wraps), when narrower; a container query on the form
  (`field.module.css`), no JS measure. Why the form and not the row: a row is a subgrid of the form's columns, and a row
  made a container is laid out alone, off the shared label column. A control opts in by `data-wide`; a single-field row
  is the narrow form's (styles §5).

## 2. A number

- **An empty number field shows its `placeholder`** (`NumberField`): a default or a word, muted, the native placeholder,
  so a reader announces it as one; a number reads as the field's own numbers. It is never the value: an empty field
  commits no number. Why: a default written as the value reads as a choice someone made.
- **An emptied number field** commits nothing and its old value comes back, unless the caller takes it (`NumberField`'s
  `onClear`): called once when a person empties a field that held a value and commits that (blur, Enter), the caller
  setting what empty means (no value: the placeholder shows; a default); a value it leaves as it is shows again, so what
  is drawn is never other than what is held. With `onClear` an emptied field is a draft: it owns Escape as a text's does
  (params §2), the value back and nothing called. Why both: a field whose value may be absent needs a way there, and one
  whose value may not must never be left without one.

## 3. A value and its edit

- **An edit has a phase** (`FieldBinding.gesture`, a form's `gesture(path)`; a binding made from another passes its
  parent's on, `within`): a slider begins at its press (pointerdown, or a key that moves it), is live between (the frame
  lane), commits at its release with the last value (pointerup, its key's keyup, `change`, blur), and cancels on
  `pointercancel`, Escape or its row's end. A switch, a select, a typed number: one set, one edit. Why the field: the
  views' press wrappers guessed the end with timers and missed keyboard drags. **Amendment** (a public API, approved by
  the author, 2026-11-30): `FieldBinding.gesture`.
