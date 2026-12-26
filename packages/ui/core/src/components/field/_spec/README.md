# Field: the specification

`packages/ui/core/src/components/field/`: a form's rows and its fields without a params model, so an app's own form is
drawn as a generated one, and the one edit of every field that a press, a drag or typing changes. Layout is the styles
spec's (styles §5). Code comments cite its sections (`field §1`).

| File               | What                                                                                          |
| ------------------ | --------------------------------------------------------------------------------------------- |
| `row.tsx`          | `Row`, `FormGroup`, `FormGroupSection`, `describeBy` (§1)                                     |
| `choice-row.tsx`   | `ChoiceRow`: a row with a select (§1)                                                         |
| `fact-row.tsx`     | `FactList`, `FactRow`: what is read, not set (§1)                                             |
| `number-field.tsx` | `NumberField` (§2)                                                                            |
| `number-input.tsx` | `NumberInput` and its numbers: `parseNumber`, `holdNumber`, `formatNumber` (§2)               |
| `draft.ts`         | `escapeDraft`: a half-typed text given back at Escape (§2)                                    |
| `slider.tsx`       | `Slider`, `Unit`, `DraggedFieldProps` (§3, §4)                                                |
| `interval.tsx`     | `Interval`: two numbers, two knobs on a track or two fields (§3, §4)                          |
| `field-edit.ts`    | `fieldEdit`, `rangeEvents`, `editDrag`, `frameInput`: an edit from its press to its end (§3)  |
| `field-binding.ts` | `FieldBinding`, `FieldGesture`, `within`, `keyBinding`, `heldEdit`: a value and its edit (§3) |
| `field.module.css` | the form's columns, rows, labels and fields, one sheet for these and `ParamsForm`             |

## 1. A row

- **An app's own rows among a form's** (`Row`, in a `FormGroup` or its section): on the forms' columns and inset, so
  their labels, values and lines are one with the generated rows', side by side and stacked. **A line under a row** (its
  error, why it is disabled, an own row's `note`) is under its value: on the value column, or from the row's start where
  the value goes under its label; a `note` describes its row's controls (`aria-describedby`), as a reason does. Why: a
  line a column off reads as another row's, and one beside the value takes the value's width.
- **A few choices among switch rows** (`FormGroup values="end"`): each control at the trailing edge, where the switches
  stand. Why: a select beside its label over a switch at the end makes two right edges in a small panel.
- **An own row's end** (`Row`'s `end`: a reset, an option's toggle): after its value, at the value column's end, never
  shrunk; the note still under the value and describing the end's controls too. Why: a value with a trailing control
  otherwise needed the app's own row, off the form's columns.
- **A row's note may change** (a state: a check's answer): its line is there while it has words, takes no room without,
  and describes the controls throughout. `hidden` (a value or a state) takes the row out, its control kept. `data` is
  the app's handle on it for tests (`data-*`), never a class.
- **A choice** (`ChoiceRow`): a label (its `help` in it) and a select; an option that is out greyed with why
  (`unavailable`), the whole row out (`disabled`), `several` as a field's (§4). **Facts** (`FactList`, `FactRow`): a
  description list on the form's columns, each value cut to one line, whole in its tooltip. Why a list of its own: what
  is read is not a form's control, and still lines up with one.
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
  is drawn is never other than what is held. Why both: a field whose value may be absent needs a way there, and one
  whose value may not must never be left without one.
- **What is typed before Enter or blur is a draft, and it owns Escape** (`escapeDraft`, as a text's does: params §2): a
  half-typed number, an emptied field, a color's text go back to what is held, nothing told, the focus kept; the next
  Escape is the overlay's. A value set from elsewhere ends the draft. Why: Escape backs out the nearest thing, and a
  popover that closed on a half-typed number committed it by the blur.

## 3. A value and its edit

- **An edit has a phase, one for every field** (`fieldEdit`): `begin` at the press, `change` live between, `commit` at
  the release (one step), `cancel` to the value before. A change outside a press (typed, a pick, a wheel of keys that
  hold nothing) is an edit of its own. One whose value is the one before (`FieldEdit.differs`) can be told as a cancel,
  so it is no step. Used by `Slider`, `Interval`, `ColorPicker`, `Swatches`' color, the histogram's markers,
  `TransferFunction`, a line graph and the playback scrubbers; an app's own field takes it too.
- **A text typed live** (`TextInput`'s `gesture`, `begin('text')`) is one edit: the first letter begins it, Enter or
  leaving the field (blur, the window left, the field disabled) commits one step, Escape gives the text back with the
  focus kept, and typing on is the next edit. Text as it was is no step, and Escape is then not the field's. The field
  gone commits. A text put in without the focus is a step of its own. Without a `gesture` the field tells what is typed
  and holds nothing; a search never has one (its Escape empties it). Why a commit where a drag cancels: a text is whole
  at every letter. A text applied at Enter alone is a draft (§2), not this.
- **What ends it.** The release: a pointer's up, a range's `change`, a held key's keyup or blur. Cancelled: Escape
  anywhere while it is held (`dragEscape`, dom §6: no popover and no Escape ladder hears that key), a `pointercancel` or
  lost capture, a move with no button down (the release was missed), another press, the field gone or paused. What a
  press does after its Escape changes nothing until its release. Why not the views: a press caught around a field
  guessed its end with timers and missed the keys.
- **One end** (`FieldEdit.end(how)`): every way above goes through it, a throw at any of the host's or the field's
  callbacks too. It drops the value waiting for its frame (a commit tells it first), gives up Escape and what the edit
  listened to, and ends the transaction, so nothing is held or sent afterwards; a host whose `begin` throws has begun
  nothing.
- **A key's keyup can go missing**: macOS sends none for a key let go while Cmd is held, nor does another window. So an
  arrow with Cmd, Ctrl or Alt begins no edit, and one of these pressed or the window's blur commits the edit open; Shift
  only makes the step larger.
- **One write a frame** (`FieldEdit.offer`, dom §3), the last place written at the release. A press that moves nothing,
  or ends where it began, sets nothing.
- **A host may answer late** (a run a value, an engine's frame): a field compares with, shows and goes on from the last
  value it told, until the host has it (`FieldEdit.value`): there and back again, Escape before the first one landed and
  quick arrow taps are each right, and a knob never jumps to an older value. A value of the host's that was never told
  is somebody else's and wins at once; a host silent a moment after the release has refused, and the field shows the
  host's again. In the edit, not in a host: any host may be late.
- **An edit is one pointer's**: a second finger's press on the same edit (an `Interval`'s other knob) waits for its own
  next press, its knob where it was.
- **A throw of the host's lets go too**: the edit ends (One end), and the error goes on to the app.
- **The host's side is a `FieldGesture`** (`FieldBinding.gesture`, a form's `gesture(path)`; a binding made from another
  passes its parent's on, `within`): a transaction, whose `cancel` puts the value back. Without one a cancel tells
  `onChange` the value before. `heldEdit` makes one of a transaction that is begun at the first change (a list's row, a
  press that may pick nothing).
- **From an input to an edit**: `rangeEvents` for a native range (its keys too), `editDrag` for a pointer over an
  element (places as fractions of its box, read at each step). A second finger is not the drag's.

## 4. A unit, several values

- **A unit** (`unit`: `Slider`, `Interval`, `NumberField`): after the number, muted, in the forms' unit column, and read
  with it (`aria-valuetext`; a typed field's description). A state keeps its place while it is empty; without a unit
  there is no element and no room.
- **Several values** (`several`: those, `ColorPicker`, `Swatches`): the field stands for values that differ. No number,
  no knob's place, no color and no tile is shown as theirs: a dash, and "Several values" to a reader and in the tooltip
  (`severalText`). The first change is for all, even to the value one of them has. A cancel is the `gesture`'s to undo:
  the field has no one value before. Why never the first one's value: it reads as everyone's.
