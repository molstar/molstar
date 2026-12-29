# Commands: the specification

`@molstar/ui`'s command layer (`src/commands/`, DOM-free but `help-view`; a module each, no barrel). The rules the code
relies on and why; code comments cite its sections (`commands §3.3`). The code is the truth for how. The command menu
that draws it is §5.

| File                  | What                                                                                        |
| --------------------- | ------------------------------------------------------------------------------------------- |
| `types.ts`            | `CommandDefinition`, groups, presets, results and outcomes, the ports (formats, preview, …) |
| `registry.ts`         | `CommandRegistry`: commands, groups, owners, lazy commands (§4.1–4.2)                       |
| `lazy-runs.ts`        | `lazyRuns`: a stub's run loaded at its first run (§4.2.1)                                   |
| `fields.ts`           | `Field`, `Fields`, `fieldsOf`: what a command takes, as plain data (§2.7)                   |
| `flat-fields.ts`      | which fields read in the sentence, and a value in one (§2.2)                                |
| `arguments.ts`        | `startArgs`, `completeArgs`, `readFormats`: a run's arguments, for every way in (§2.5)      |
| `catalogue.ts`        | the catalogue's entries, what a command takes as data (§4.9)                                |
| `query.ts`            | what typed text matches (§4.3; its fit: text §1)                                            |
| `manager.ts`          | `CommandManager`: open, run, outcomes, recents, shared arguments, keys (§4)                 |
| `manager-options.ts`  | `CommandManagerOptions`, `RunAhead`, `AheadOf`: what an app composes it with (§4)           |
| `picks.ts`            | `Picks` (internal): a pick opened, its form, what still loads to open (§4.2.1, §4.4)        |
| `run-starter.ts`      | `RunStarter` (internal): one run from its values to its end (§4.6–4.8)                      |
| `run-arguments.ts`    | `RunArguments` (internal): what a command would run with, shared values (§2.3, §2.5)        |
| `outcome-reports.ts`  | `OutcomeReports` (internal): who is told what came of a run (§4.10)                         |
| `definition.ts`       | what a definition says now: its effect, title, why it cannot run (§2)                       |
| `failure.ts`          | a run's throw as a failure (§4.6)                                                           |
| `run-queue.ts`        | `RunQueue`: every run in flight and the lane, by effect (§4.7)                              |
| `group.ts`            | `group`'s types; `RunGroups` (internal): several runs as one step, joining (§4.6, §4.7)     |
| `validate.ts`         | `checkArgs`, `mergeArgs`: a host's args against the fields, every kind (§4.6)               |
| `browse.ts`           | the menu's highlighted row, previewed and counted (§4.5)                                    |
| `invocation-state.ts` | `InvocationState`, `InvocationInit` (§3.1)                                                  |
| `invocation-model.ts` | `InvocationModel`: values, derived views, `set`, reshaping, moving, the preview (§3.1–3.7)  |
| `invocation.ts`       | `CommandInvocation`: typing, choosing, Enter/Tab, the run, the assistant (§3.3, §3.5)       |
| `sentence.ts`         | pure: building the params, the sentence's fields, the choices, the options (§3.2–3.4)       |
| `tail.ts`             | reading the words typed after an alias (§3.6)                                               |
| `keymap.ts`           | the keymap's layers, the per-key index (§6)                                                 |
| `contexts.ts`         | `KeyContexts`: the key contexts an app enters (§6.2)                                        |
| `escape.ts`           | `escapeLadder`, `EscapeRung`: the Escape ladder (shell §4)                                  |
| `actions.ts`          | `actionOf`, `followAction`: the actions that name a command (§7)                            |
| `keys-model.ts`       | `KeysModel`: what Help lists, conflicts, keys recorded, cleared, reset (§6.6)               |
| `bindings-view.tsx`   | `BindingGroups`: keys and gestures listed with no manager (§6.6)                            |
| `help-view.tsx`       | `HelpView`: the one view in the layer, over `KeysModel` (§6.6)                              |

## 1. The layer

- **Commands are user-facing**: string ids, titles, categories, arguments, enablement, keys. Menus, keys, buttons and an
  assistant reach an app's operations through them. Why: one definition, every way in agrees (enablement, keys,
  overrides).
- **Generic over its context** (`CommandManager<Ctx>`): no DOM, no app; runs in Node. A key event, a target and a scope
  are read through the few fields they have (`KeyEventLike`; `getAttribute`, `tagName`, `parentNode`).
- **States are core's** (`@molstar/core/reactive`): `State`, `derive`, `Subject` for outcomes; the manager and the
  invocation are `ReactiveModel`s (`retire` ends them). No rxjs.

## 2. Definition

`CommandDefinition<Ctx>`: `id`, `title`, `category`, `icon?` (an `IconName`), `thumbnail?`, `description?` (§5.1),
`group?`, `listed?`, `alias?`, `priority?(ctx)` (§4.3), `shortcut?`, `repeats?` (§6.1), `scope?`,
`when?(ctx, given?): true | string | CommandRefusal` (a reason greys it and says why; `given`: the values it would run
with, as far as they are set; `whenChanged?`: a state of what it reads besides the context, §7), `on?(ctx, given?)`
(§2.6), `params?(ctx, values)`, `ask?` (§2.1), `fields?`, `primary?` (§2.2), `action?`, `reshapes?`, `presets?`
(`presetsChanged?`: its list is made again when a part loaded), `defaults?`, `preview?`, `count?`,
`check?(args, ctx): string | undefined | CommandRefusal`, `effect?` (§2.4), `cancellable?` (§4.7),
`dryRun?(args, ctx, signal, options?)` (§4.6), `run(args, ctx, signal, options?)`, `assist?`, `view?`.

- **A refusal for a program**: `when` and `check` may answer a `CommandRefusal` (`{ message, code, data?, field? }`; a
  `check`'s `field` names the param: the outcome's `field`, the form's) instead of a string. The menu, a button and the
  invocation show `message` as they show a string; a host's `run` carries `{ code, data }` as the outcome's `detail`
  (`blocked` from `when`, `invalid` from `check`), and `describe` returns `message` as `reason` and the refusal as
  `detail` (§4.6). Why: a host's program reads a stable code (a need missing, a confirmation required), never the words.
- **`run`'s fourth argument** is the run's options (`CommandRunOptions`, §4.6), passed on every path (the menu's, a
  key's, a host's, a group's): the caller's `origin` and `gesture`, the run's own `signal`, an `onProgress` the manager
  made, and `callerSignal`, the signal the caller gave (a run made inside another passes that run's: a host finds the
  run it is part of by it, to carry its origin). `dryRun` gets the caller's options too (a policy check reads the
  origin). Optional in the type so a command written for three arguments, and a direct call, stay valid.

- **Arguments are fields** (§2.7), below called params, as the definition's member is. `formFields`
  (`commands/flat-fields.ts`) reads the sentence's: text, string selects, booleans, numbers, and a free value (`value`)
  whose field hint names a format, read as its text (a target: text or a host's object, which no field holds). Every
  other param that is not hidden is an option (§3.4). `CommandValues` are the sentence's flat values; `CommandArgs` what
  a run gets (§3.5).
- **Results** (`CommandResult`: `message`, `detail`, `ops`, `undoable`, `changed`, `data`) reach the host through
  `outcomes` (`done`, `failed`, `cancelled`, `blocked`; whose, §4.10): events, never replayed.

### 2.1 How a command runs

- **Right away**: no `params`, or `ask: false`; picked, it runs with what §2.5 builds.
- **As a sentence**: with `params`, `open` gives a `CommandInvocation` (§3).
- **What it takes is apart from whether it asks**: `params` says it for every way in; `ask: false` says the menu runs it
  as it is. Why: a row that acts on what the menu was opened for takes a target, and a person who picked it has nothing
  to say; without `params` neither a script nor a catalogue could know. A key held (`repeats`), a preview at rest and a
  count (§4.5) are for a command that runs right away; words typed after an alias are for one that asks.
- **In its place in the UI**: `view` (a card, a tab) for what needs a panel (picking in 3D, several steps).

### 2.2 Fields and formats

- `fields` by param name (`CommandFieldHint`): `before` (a quiet word: "as", "in"), `format` (a named input type),
  `presets` (a number's ready values, `n` or `[n, label]`).
- **`primary`**: the few params a person sets (Download sample: its source and ID). The sentence holds those and every
  required one; the rest that would read inline are the Options (§3.4). Absent: every param that reads inline. Why
  declared: which params matter is the command's, and a sentence of every param read as too much.
- **Formats** are looked up through the `CommandFormats` port: `hint(ctx)`, `check(text, ctx)` (`{ ok, value }` or a
  message, `unreadable` for words), `complete(text, ctx)` (a completion with `fill` fills the text for editing). Why a
  port: what a "selection" or a "color" reads as is the app's. Without the port, or for a name it does not have, the
  field is plain text.
- **`invalid` or `not-found`**: a refusal with `notFound` read the text but it names nothing there is (a layer the
  document lacks); without it the text is not the format's. The sentence shows the first as a warning, the second as an
  error (§5.3); a host's run is `not-found` or `invalid` on the field (§4.6). Why: "fix what you typed" and "that is not
  there" are different answers, for a person and a program.
- **A long explanation**: a completion's `explanation` (a query read back, lines kept) is drawn whole under the choices
  while it is highlighted; `detail` stays one line.
- **A value's label** (`label(value, ctx)`): how a value the format gave reads in the sentence (an item's ref as its
  name), guarded (`formatLabel`: a throw or none reads the value). The value stays what the run gets.
- **A second control** (`control(text, ctx)`: `FormatControl`, `label`, `options`, `default`): a few named values beside
  the field while they apply to its text (a query's language while the text reads as a query). The value picked is the
  invocation's, per field (`state.controls`; `invocation.control`, `setControl`), and every call into the format gets it
  as its last argument (`withControl`): the choices, Enter and the run's last check read the field by it. What the run
  gets is what `check` made of the text with it. Why per field in the invocation: the format is shared by every command
  and field; the pick belongs to this sentence.
- **Every call into a format is guarded**: `check` through `checkFormat` (`format.ts`), which reads a throw as text the
  format does not take, its message the error; `complete` and `hint` as nothing. Why: a format is the app's code, and
  every reader (typing, the tail, Enter, the run's last check) must leave the invocation editable; a throw out of the
  run's check once left it running for good.

### 2.3 Groups and shared arguments

- **Groups** (`CommandGroup`: `id`, `title`, `icon?`, `parent?`, `order?`, `shared?`) nest commands for browsing only: a
  search from the top finds every command at any depth. Browsing a group lists its subgroups by `order`, then its
  commands by their own `order` (lower first, registration order otherwise). Why: a group's everyday rows (quick styles,
  presets) lead whenever they were registered (a lazy source registers late).
- **A shared argument** (`shared`: `name`, `title`, `options`, `default`) is set once for a group (`setShared`,
  `sharedValue`) and is offered to whichever command in it runs, at any depth (§2.5). Why: a few mode buttons, not a
  copy of the list per mode.

### 2.4 Effect

`effect` (`CommandEffect`) says what a run may change, and so what runs beside it (§4.7): `commit` (the document; the
default), `view` (what is looked at), `transient` (previews, highlight), `read` (nothing; returns data), `output`
(nothing; returns a file), `history` (undo, redo). Why the default is `commit`: a command written before effects keeps
one lane run at a time, as it had. The effect decides concurrency, never `when`: `when` says only whether it can run.

### 2.5 The arguments: one way in

`arguments.ts` builds them, whatever started the run: a menu's row, a key, a button, a preset, a form, a host's `run`, a
script, a preview.

- **`startArgs`**, later over earlier: the command's `defaults(ctx)`; what is **offered** (its groups' shared values,
  then `offered`: what the menu was opened for), meant for whichever command takes them; what is **given** (a preset's,
  a button's, a host's), meant for this one. A value `undefined` is not given. `params(ctx, values)` is built from all
  of them, so params that follow a value follow it from anywhere.
- **What does not fit** (no such param, or not of its kind) of the defaults and the offered is left out. Of the given: a
  run fails, `invalid` on the field; a form leaves the field for the person to say. Why apart: an offer is not a claim
  about the command, a given value is.
- **`missingArg`**: a field that says `required` (a param's `isRequired`) and has no value yet refuses the run,
  `invalid` on it, before any default is filled in; a form starts with its default and sends it. Why: v5's forms start
  with an example (an entry, a URL), and a program that forgot the argument would load it.
- **`readFormats`**: a text a format reads becomes what the format makes of it (an item's name its ref).
- **`completeArgs`**: the params' defaults under the values, part by part (a group given one value keeps the rest, a
  mapped option its own), optional ones left out unless given.
- A command without `params` gets what is given to it as it is, and its groups' shared values (its group says that its
  commands take them); what is offered besides fits nothing of it, so it is left out.
- Why one place: a button and a script that name the same values get the same run, and an app keeps no store of its own
  to carry them.

### 2.6 A toggle's state

`on?(ctx, given?)`: whether what the command turns is on now, for the values it would run with: the state it lives in
(the same at each reading, never made there), or a plain value, which only a change of the context reads again.
`manager.on(command, given?)` reads it (a throw reads as none), and every listing carries it (`CommandMatch.on`). **What
shows it follows it** (`followOn`), while it is shown: the menu's row has a check after its title and `aria-checked`
(§5.1), a button whose action names it is pressed (`aria-pressed`, §7). A row not drawn and a closed menu follow
nothing. Why a state: what a command turns changes without the context (a shell's, a player's), and a check in an open
menu must not go stale. Undefined: the command has no state (it does something each time). Why on the command: its
button, its row and a program say the same of it, and none keeps a copy; why not in the title ("Hide the legends"): a
title that turns is not found by the word a person knows.

### 2.7 Fields

- **`params` gives `Fields`** (`fields.ts`): by name, plain data with a `kind` (text, boolean, number, select,
  multi-select, color, interval, vec3, mat4, group, object-list, mapped, conditioned, value, custom), a `defaultValue`,
  and `label`, `description`, `optional`, `required`, `hidden`, `hideIf`, `same`. The defaults, the checks, the sentence
  and the catalogue read these. Why: an app has commands without a params library.
- **`hideIf(values)`**: the field says nothing with these values (what a run would get now). The sentence, the caret and
  the Options leave it out while it holds and it is never asked for; its value, set before, stays and is sent, as in a
  params form; a program's is taken. Why: a field that does nothing reads as one that is broken.
- **`custom` is a type of the app's**: it says itself how a value is checked (`check`), how a program gives it
  (`describe`) and what it is `like`. Why: the layer names no type it does not draw or check itself.
- **`readParam`** (`CommandManagerOptions`) reads a definition that is no field (it has no `kind`); fields and
  definitions may stand side by side, in one manager and in one command. `paramField` (`forms/param-fields`, params §6)
  reads core's `ParamDefinition`. Without a reader such a command throws, naming the param and the option, and the
  console says it once a command: a row, a preview or a header menu lives on without its values. `checkArgs`,
  `mergeArgs` and `defaultsOf` throw on what is no field, never take any value. Why given and not imported: the reader
  loads core's params (vectors, colors, assets), several times the layer's own weight.
- **The command's own form** and the Options fold get what `params` gave (`CommandOptions.params`), not the fields made
  of it. Why: a form draws more of a definition (a help, a preset, a legend) than a command reads.

## 3. The invocation

### 3.1 State

`invocation.state` is one `State<InvocationState>` (compared shallowly): `status` (`editing`, `resolving` while the
assistant reads, `running`, `cancelling`, `done`, `closed`; a failed run goes back to `editing` with the error),
`params`, `fields` (the sentence's), `formOnly` (the options' names), `action`, `values`, `optionValues`, `field` (the
active one), `text`, `pick`, `proposed`, `missing`, `error` (`{ field?, message, hint? }`), `canAssist`, `note`,
`escalated`, `blocked`, `result`.

- **Values start** as every run's do (§2.5), then the typed tail (§3.6); those that do not fit are left out, not thrown.
  What the sentence does not hold starts as an option set (§3.4).
- **The views are derived** from narrow slices of the state (`sentence`, `choices`, `options`): typing tells the
  choices, not the sentence or the options. Why: the menu redraws only what changed (reactive §4).
- **Edits are refused unless `editing`**: while the assistant resolves or a run is in flight, `set`, `type`, `focus` do
  nothing.

### 3.2 The sentence

`invocation.sentence`: the fields in order (`SentenceField`: the `FormFieldView` with `value`, `display`,
`defaultValue`, `defaultDisplay`, `empty`, `active`, `proposed`, `differs`, `error`).

- **The active field** is the first empty one at the start (the last when all are filled). Taking a value moves on: the
  next empty required field after it (wrapping), then the next empty one.
- **Moving**: `focus(id)`, `step(±1)` (wrapping), `tab(±1)` (assist, else take a choice, else step), `back()` (an empty
  text: clear the value, else the previous field; false at the start: the menu goes back to its list).
- **Required** is the param's (not optional). An empty optional field stands for its default (`defaultDisplay`). One
  that says `required` with a default (`suggested`) does so too: its example is shown and sent, follows what reshapes it
  (another source, its own example), and is asked before the optional ones, so that typing replaces it. `differs`
  compares with the param's default (`isSameValue`: what they hold, or the field's `same`).

### 3.3 Choices

`invocation.choices` (`FieldChoices`, none without an active field): always the active field's, whatever it holds.

- A select: its options, an exact value or label first, then by fuzzy match on the label; a boolean: on and off; a
  format: its completions, what the text reads as first (`detail: 'as typed'`), and its `hint`; a number: its presets
  that fit and, for a slider (min and max), its `range`; a text without a format: nothing. The field's value is marked
  `current`.
- **What it follows**: the fields, the active field and its own value, the text, the context; a set of another field or
  of an option does not list the choices again. Typing is one change (the text and its `pick` in a `batch`), listing the
  choices once.
- **`invocation.range`** (`FieldRange`: the field, min, max, step): the active slider's bounds, the same object while
  they stand (compared shallowly). A view keyed on it (the slider under the pointer) is not built again as the value
  changes; keyed on `choices`, which are made anew with each value, a drag ended after its first step.
- **`pick`** is the highlighted item: typing highlights the first (not for a number: a typed number is taken as typed),
  `move(±1)` wraps, `point(i)` follows the pointer. The preview shows the highlighted item (§3.7).
- **`accept(i?)`** takes the highlighted item (a `fill` item goes into the text instead), else reads the text: a number
  ("60%" is 0.6), an option by value or label, a format's `check`, plain text. A refusal is the field's `error`.

### 3.4 Every param is editable

- **`set(name, value)` takes any param**: a field of the sentence (checked by its kind; moves on unless `stay`), or an
  option, a form-only or hidden param (kept in `optionValues`, given to the run, the preview and `check` over its
  default). `undefined` or `clear(name)` empties a field or puts an option back. Why: the menu's Options fold (and a
  command's own form) edit the same invocation; no param needs a panel just to be set.
- **`invocation.options`** (`InvocationOptions`): `values` (set over the defaults), `changed` (`{ name, label, value }`
  in order: what differs from the default, the fold's summary).
- **Reshaping**: a param in `reshapes`, set or cleared (a field or an option), builds the params again from the
  sentence's values and the options, keeping what still fits; a build that throws keeps the params and says why on the
  field.

### 3.5 Running

- `enter()`, from any field: take what is typed or highlighted, then `confirm()` (so it runs when no required field is
  empty: an empty optional one stands for its default; else the caret goes to the empty required one). Why: a person who
  typed the one value a command needs and pressed Enter means run it.
- `confirm()`: refused with `blocked` or a missing field (the active field goes there); then `when`, the formats and
  `check(args)` are asked again; then `run(args, ctx, signal)`. Done closes it (through the manager) and clears the
  preview; a failure stays open with the error; `cancel()` aborts the signal, and a run that settles aborted reports
  `cancelled` (one that lands anyway is `done`: its effect is there). A failure's error is its message, and the thrown
  error's `hint` and `field` when it has them (a coded error's): the field, one of the sentence's, becomes the active
  one, so the caret is where the problem is (`runError`). The last check reads each field's text as typed (with its
  control), not the value a format rewrote it into; a host's run checks the value it gives, so a format's value must
  read back as itself (its output is text it accepts).
- `args()` = the sentence's values and the options set, completed (§2.5). Optional fields left empty are absent.
- `blocked` is asked with `args()`, again as they change: a target picked may be what it cannot run on.
- **The assistant** (`CommandAssistant`, with `assist` on the command): words a field cannot read set `canAssist`; Tab
  asks `propose` (values marked proposed, an answer that is `done`, or `escalate` with the words kept).

### 3.6 The tail

Words after a direct alias (§4.3), read in three passes (`tail.ts`): a field's before-word starts its value up to the
next before-word; then words naming an option or a listed format value; then what is left, read by an open field's
format as one run. What no field takes is typed into the first empty field (and taken when its format reads it).

### 3.7 The preview

Drawn into the `PreviewSink` while editing, once the required fields are filled (with the highlighted choice) and `when`
allows; cleared otherwise and on close. Drawn again only when the values, the options, the highlighted choice or the
context (`previewDeps`, item by item) changed. A run keeps it as it was (its own edit must not redraw it); done clears
it.

## 4. The manager

`CommandManager<Ctx>`; options: `context`, and optionally `formats` (§2.2), `preview`, `assistant`, `recents`
(`RecentsStore`), `maxRecents`, `previewDeps`, `keymap`, `browseDelay`, `painted` (§4.7), `unknown` (§4.6).

### 4.1 Registration

- **`register(defs)` is one change of `commands`** and returns its undo (one change too), which cancels a run of theirs
  (it then reports to no one) and closes their invocation. An id already registered (or repeated) throws, naming it, and
  nothing is added. `registerGroups` likewise. Why one change: a screen registers hundreds; each change re-derives every
  reader (and the key index, §6.1).
- `get`, `groupPath`, `children`, `inGroup` serve browsing; lists are indexed by id once per list.

### 4.2 Lazy commands

`registerLazy({ make })`: made when wanted, not at each change of what they come from. `stale()` marks them; the next
`query`, `children`, `groupPath`, a `get` of an id they may hold (one they made, or one not registered) or a key the
app's or the person's layer binds makes them, or a microtask while a view holds `want()`, so a render never registers.
`registered(id)` looks a command up without making anything: what a derived value or a render reads (a followed action,
§7, holds `want()` and reads with `registered`). One make's swaps, every stale contribution's, are one change (`batch`):
one made later reads the commands of one made before it, so a make derived from the lists (a menu's groups) settles in
that change. `make` returning `undefined` keeps what was made; one that throws is logged, and the next change tries
again. An unbound key makes nothing (`handleKey` runs at every keystroke).

#### 4.2.1 Lazy runs

`lazyRuns(stubs, load, make, { alive?, error? })` (`lazy-runs.ts`): a command whole but its `run` (the stub: id, title,
params, `when`, `check`, a host's own fields: the one definition, listed, keyed and checked before anything loads), and
a chunk that gives the runs by id. Generic over the definition (`CommandDefinition` or a host's own with a `run`).

- **The rule for every part not loaded**: it registers stubs, each the whole definition but the run. So a command is
  found, keyed, asked for, greyed with its reason and told by the catalogue before its part loads as after, and only a
  run loads it. Why: what is not listed is not there, to a person and to a program.
- **`load`** on a definition: its part is not loaded; it loads it, and is gone from the command once that is whole.
  **Every way in waits for it, then goes on with the whole command** through the one way of §2.5 (the defaults, what is
  offered, the checks), so the first pick does what the second does: a `run`; a form's run (its `when` and `check` asked
  again, the whole command's); one outcome, whichever. What the stub refuses already (`when`, its declared params) loads
  nothing.
- **A pick that loads first** (a stub without `params`, which does not say what it takes, or one that does not ask):
  `open` gives `loading` with the `result` to come (`form`, `ran`, `blocked`, `dropped`), as its part loads before it is
  opened. The menu stays and says that it loads.
- **It is one thing with one end**: loaded, or left. `close`, `cancel`, its removal and the next pick that is not
  refused (a press that runs leaves the presses that load alone, §7) leave it, and so does whatever the person does next
  in the menu's list (types, enters a group, picks another row): `dropped`, told `cancelled`, and nothing opens or runs
  later; who asked says nothing of it. Why: what opens a second after the person went on is over what they do now.
- **A stub without `params`** is told by the catalogue as `unloaded`, and `manager.load(id)` loads the part, so a
  program asks again (§4.9). Why not run at once: the first pick would do something else than the next.
- **A part that does not load** is the run's failure (`failed`, `detail.code` the loader's), told to a person as any
  refusal (§4.10).
- **The first run loads** `load()` and keeps it; runs at once share one load; a failed load is not kept, so the next run
  loads again. `make(chunk)` gives the runs once.
- **A run ended while it loads ends then** (its signal: a cancel, the owner's stop), with the signal's reason, and its
  effect never comes, though the chunk does; the load goes on for the others. Why: a load that never settles would hold
  the lane, and what a person cancelled would happen later.
- **Failures are errors with a code**, so a run's outcome carries it (§4.6): `load-failed` (each waiting run's error
  naming its own id), `make-failed` (`make` threw; tried again next run), `missing-run` (an id the chunk lacks: never a
  `TypeError`), `disposed` (`alive()` false when the load settled: nothing is made over a gone owner). The default
  error's code is `commands.lazy.<failure>`; a host passes `error(failure, { id, cause })` for its own codes.
- Why in ui: any app's rarely run commands cost the bundle their definitions only, and a stub never disagrees with its
  code. Not §4.2's lazy commands: those are lists made from data; these are code loaded once.

### 4.3 Query

`query(text, offered?, group?)`: `suggested` and `recent` (empty text), `matches` (fuzzy subsequence over the title and
the aliases, by how well the text's words fit, text §1: the title itself first, then its tier, then its score within it;
of those that fit alike, a title before another name, then by priority, then categories together, then in the order
registered; letters scattered over a title only when nothing fits better), `direct` (an alias followed by more text:
that command with the rest as its `tail`; the longest alias, one that can run first; none while the text is still the
start of a title or alias). A preset is listed only when the text says more than the command alone. A blocked direct
match lists what the whole text matches after it.

- **In a `group`** the search is over its commands alone, at any depth, as if there were no other: what is left out as a
  worse fit is compared inside it. Why: a better fit elsewhere is no reason to say that nothing matches here.
- **A preset's title** (`rowTitle`) follows its command's ("Download sample from Model DB"), or stands by itself
  (`alone`: "Side view" of "Set the camera"); either way both are searched, so the command's words still find it. Why: a
  way in may have a name of its own, and its command's before it reads as noise.
- **Priority** (`priority?(ctx)`, `manager.priority(command)`): how much a command matters now, read from the context;
  none, a non-number or a throw is 0. Empty text: `suggested` lists those above 0, highest first (registration order on
  a tie), and neither `recent` nor `matches` lists them again. Why from the context: what comes first depends on the
  app's state (loading while nothing is loaded), and the command knows what it is for.
- **Unlisted** (`listed: false`): neither a query (suggested, recent, matches, direct) nor `children` gives it, nor a
  group whose commands, at any depth, are all unlisted, and its runs never enter `recents`. Its key, `open`, `run` and
  every list of keys (Help, the menu's `?`) are as any command's. Why a field and not an effect: the effect says what
  may run beside it, not who may see it; why the keys still show: a key that works is never a secret.
- **Aliases** (`alias`): other names a search finds it by ("fetch" finds Download sample), and the words of a direct
  run. Why on the command: what a person calls it is not always its title.
- **An alias with words yields** when the whole text names another command (fuzzy over its title or an alias, the words
  after the alias starting one of its words): "fetch plot" lists Fetch the plot first, not Download sample with "plot".
  Why: a one-word alias would otherwise take over every longer name that starts with it.

### 4.4 Open, close, cancel

`open(id, tail?, preset?)` never throws: `form` (an invocation, `active`), `ran` (no params: with the preset's or the
given values over its defaults and its groups' shared ones, as a host's run, §4.6), `loading` (a stub that does not say
what it takes, §4.2.1), or `blocked` with a reason (the open invocation running; a lane command while the lane is busy,
"X is still running.", §4.7; `when`, an unknown preset, params that throw). A pick (the menu's, a key's) is refused
then; a host's `run` and a part's press (§7) wait in it. A pick or a press refused changes nothing: the open form, the
row browsed and what loads stay. A form opened while the lane was free and confirmed after a lane run started waits for
its turn (`onRun` returns the turn; its status stays `running`). `close()` (false while its run is in flight, queued or
not), `cancel(id?)` (the run with that id, else the open invocation's, else the pick that still loads, else the one
holding the lane; the one way to stop a run, false for one that cannot, §4.7), `running` (the run holding the lane),
`runs` (every run in flight, §4.7), `outcomes`, `recents`.

### 4.5 Browsing

`browse(id | undefined)`, `browsing`: the menu names its highlighted command once the person moved through the list
(§5.1); one without params that can run is previewed and counted (`count`) after `browseDelay` (80 ms), so moving
through the list computes only where it rests. A new highlight, none, or `open` aborts the count's signal and clears the
preview.

### 4.6 A host's run

A field's format checks a host's text as the menu's does, and the run gets what the format made of it (an item's name as
its ref). `run(id, args?, options?: CommandRunOptions)` (`{ signal?, dryRun?, origin?, gesture?, onProgress? }`; named
apart from `history`'s `RunOptions`) runs a command without an invocation and returns a `RunOutcome`, never thrown:
`{ ok: true, value?, message?, result }` (`value`: the result's `data`, or a dry run's value) or
`{ ok: false, code, message, hint?, detail?, field?, allowed? }` (`code`: `not-found`, `invalid`, `blocked`, `aborted`,
`failed`; `detail`: the `code` and `data` a failing run threw with, or a `when` or `check` refusal's, §2). Why: a host,
a test and an assistant reach the same commands the menu does, with the same checks, and read a result instead of the
outcome stream; the shape is the one a host's typed results share, so a host layer passes it through. `run<T>` names
what `value` holds; it is untyped (`any`) by default, as a parsed value is, because a host layer that types its commands
by id narrows it.

- **It checks what the menu checks**, in this order: the args against the params (`checkArgs`: an unknown key, a
  select's value not among its options, a number out of its range or not a number, a boolean or text of another type,
  inside groups too) is `invalid` with `field` and `allowed` (the keys, the options, `"min–max"`; EC-246); then `when`
  is `blocked`; then each field's format and `check` are `invalid` (a refusal's object as `detail`, §2), a format's
  `notFound` refusal `not-found` on its field (§2.2); a run that throws is `failed` with the error's `code` and `data`
  as `detail`, and its `hint` and `field` when it has them. A command without params takes its `defaults` and its
  groups' shared values under the given args, unchecked (it has no schema).
- **Args are completed** as the menu's are: the params' defaults, the groups' shared values the params name, then the
  given args, merged by the params (`mergeArgs`): a group's object into its default, a value left `undefined` skipped,
  so a default is never lost; a `mapped` value's `name` (else the default's) and its `params` merged over that name's
  defaults, so `{ name }` alone, or `{ params: {} }`, runs with every default. `checkArgs` checks every kind the form
  edits: selects and multi-selects, numbers, booleans, text, groups (a group's value must be an object); a `mapped`
  value's `name` among its options and its `params` by the param that name maps to (`theme.params.steps`); a
  `conditioned` value by its condition's param; a color (an integer `0x000000–0xFFFFFF`); a `vec3`, an `interval` and a
  `mat4` (their length of finite numbers, in the param's range); an `object-list` item by item (`marks[0].weight`); a
  `color-list`'s `kind` and entries. Other kinds (refs, files, scripts, converted) pass unchecked: they are the app's.
- **`dryRun: true`** calls the command's `dryRun(args, ctx, signal, options)` (`run`'s order) beside every run (it
  changes nothing, so it takes no lane), reports no outcome, and returns its value as `value`; a command without one is
  `invalid`. `args` is typed `object` in the definition so a host's definition may name its own args type.
- **`signal`**: aborted before the call, or while the run waits in the lane, is `aborted` and nothing ran; aborted while
  it runs, the run's own signal aborts, and the result is `aborted` if the run gave up, `done` if its effect landed.
- **Outcomes**: which runs `outcomes` tells is by who asked (§4.10); a run whose registration went while it ran is told
  to no one.
- **The options a command reads**: `origin` (who asked; the host's names, a string here: the manager does not read it;
  on the menu's, the palette's and the keys' paths it passes `person`; absent, the caller said nothing: an app's own
  call), `gesture` (a host makes runs of one gesture one history step), `onProgress({ current, max, label? })` (the
  command reports; the manager writes it to the run's `progress` in `runs`, then calls the caller's). They reach the
  command as `run`'s fourth argument (§2), its `signal` the run's own, `dryRun` left out.
- **`endGesture(gesture, { discard? })`** ends a gesture's step now (the manager's `endGesture` option, the host's
  history: the struct runner closes the open group its runs joined): a transaction's commit calls it (§4.8), so the step
  is told at release, not at the next other run, and an unrelated later run of the same coalescing key is a step of its
  own. `discard`: what its runs changed was put back (a cancelled drag), no step. Why: a step left open until another
  run joined unrelated runs and told History late.
- **`changed`** on `CommandResult`: `false` says the run changed nothing, so a host adds no history step; absent, the
  command does not say. A group's is true when any inner run's was, false when every one said false, else absent.
- **An unknown id** (`run`, `load`, `open`) is `not-found` with the nearest id there is ("did you mean", core's
  `nearest`). A run's or a load's asks the manager's `unknown(id)` first: the app's words for an id it knows and does
  not have here (which part brings it). Why a promise: the app's list of them is fetched for the mistake, not at the
  start.
- **Lazy commands**: `run` looks the id up with `get`, which makes a stale lazy source first (§4.2).
- **`describe(id)`**: whether a `run` would start now, before a press: `{ available: true }`,
  `{ available: false, reason, detail? }` (its `when`, `detail` its `CommandRefusal`; a `history` command while the lane
  is busy, §4.7), `undefined` for an unknown id. A lane command behind a busy lane is available: it queues. Why: a host
  disables its own button with the reason, as the menu greys a row.
- **`group(label, fn, hooks?, options?)`** runs several commands as one step, all or nothing, and returns a `RunOutcome`
  (never thrown). It takes the lane as one `commit` run titled `label` (`id` `group` in `runs` and on `outcomes`); `fn`
  gets a `GroupScope`, `{ signal, run, group }`: `run` bound to the group, its runs passing the group's lane inline
  (§4.7) and taking the group's `signal`, `options.origin` and `options.scope` (a host's run scope, carried as the
  origin is; the manager never reads it) unless they give their own: an origin given alone, to a run or a group inside,
  is without the group's scope, which names the group's origin (what it may then do is the host's rule); a run's own
  signal is chained with the group's: the group's first failure aborts it too; `group(label, fn, options?)` a group
  inside this one, joined without passing the signal. The group ends after every inner run it started, awaited by `fn`
  or not: `commit` or `rollback` come only once they all settled, so a fired run never outlives its step. Whether `fn`
  runs its inner runs one after another or at once is the caller's choice. `hooks` (`CommandGroupHooks`; else the
  manager's `groupHooks`, its constructor option, read at each call): `begin(label, { origin?, scope? })` before `fn`
  (the group's own origin and scope: the host's checkpoint knows who asked), `commit()` when `fn` resolved and every
  inner run succeeded, `rollback()` otherwise. The first inner run that fails (any `ok: false`, a refusal included)
  aborts the group's signal and is the group's result; a throw of `fn` is `failed`, an abort `aborted`. One outcome for
  the group (`done`, `failed`, `cancelled`), none for its runs; the result's `data` and `value` are what `fn` returned,
  `changed` as above. A `begin` that throws fails the group with nothing to restore; a `rollback` that throws leaves the
  first failure as the result. Why hooks: ui has no history; the host installs its checkpoint once, when it makes its
  manager.
- **Joining**: a group given a running lane run's signal (`options.signal`) joins that run instead of taking the lane:
  no lane, no hooks, no outcome. Given a group's signal (a group inside a group), or the signal of any run inside a
  group (a preset run by a group composing others, a view run inside one), it joins that group: its runs are the
  group's, its failure fails the group, and the group stays one step however often it is joined. Given another lane
  run's signal (a lane command composing others), that run is the host's step; the joined group's result is its
  caller's. Why: a lane command that composes others would otherwise wait for itself. A nested call is recognized by its
  signal (or made through the scope's `group` and `run`); a call without it is a host call, which queues: from inside a
  lane run it waits for itself. The signal of a `view`, `transient` or `read` run outside any group is a host call's
  too: such a run never holds the lane, so the group queues and its caller may await it.

### 4.7 The lane: concurrency by effect

Every run (the menu's invocation, a command that does not ask, a key, a host's `run`) goes through one `RunQueue`:

- **Beside the lane**: `view`, `transient` and `read` runs start at once, beside anything (a click, a camera move during
  a load).
- **The lane**: `commit` and `output` runs take it one at a time, in the order they came (an image never shows half a
  commit); a run behind another is `queued` in `runs` until the one ahead settles. At its turn a queued run asks `when`
  again (the runs ahead changed the context), on every path: a run is `blocked`, a form's run fails and the form shows
  why. A queued run aborted leaves the queue and reports `cancelled`.
- **`history`** runs are refused while a commit or an output runs or waits (the lane busy: `blocked`, "X is still
  running."; EC-130: never queued), on every path (a form confirmed then fails with it), and take the lane when free.
- **A lane run never awaits another lane run**: one asked for from inside a running lane run that is not a group, or
  from inside any run of a group (it passes that run's `signal`, as a nested call does) would wait for itself, so it is
  refused at once (`blocked`, "X cannot run inside Y"); a `view`, `transient` or `read` run from inside runs beside.
  Lane commands compose others through a `group` given their signal (§4.6). Without its signal a nested call is not
  seen, and waits: pass it.
- **Groups in the lane**: a group holds the lane as one `commit` run; its runs (`commit` and `output` too) pass it
  inline, never queued, and are listed in `runs` beside it without holding the lane (`running` stays the group); they
  list flat, with no link to their group. A `history` run inside a group is refused as anywhere while the lane is busy.
  A host's run, a form, a press and a key that come while a group runs queue behind it, or are refused, as behind any
  lane run.
- `runs` lists every run in flight as `CommandRun` (`id`, `command`, `args?`, `effect`, `status`, `cancelling`,
  `cancellable`, `quiet?`, `gesture?`, `progress?`: the last `onProgress`, §4.6), the same object until it changes;
  `running` is the lane's running one. Why both: `running` keeps the one-at-a-time meaning every existing reader has
  (all their commands are `commit` by default), `runs` is for a task list.
- **A run is listed from the press**, one entry with one id to its end: `loading` while its command's part loads
  (§4.2.1), `queued` while the edits before it end (§4.8), another run ahead of it does or its answer is painted,
  `running` once its `run` is called. Loading, or waiting for edits, it holds no lane, and it joins behind who joined
  meanwhile: an edit's last send may be what it waits for. Why: what shows nothing at the press is pressed again.
- **What a host does before the lane** (`ahead`, the manager's option): asked of every run that is not a group's nor a
  dry run, with its arguments (none when it is refused as it stands); it answers nothing, or
  `{ start(signal, cancel), again?, ended }`. The run is listed `loading` while `start` works, stopped by its Cancel,
  then asked again whether it can run and joins the lane; what `start` gives is added to the run's options, a throw
  refuses the run. `cancel` stops this run, for a sign of the host's own. `again(signal, cancel)` after the run: options
  run it once more with them, at most 100 times (then it failed: a host at fault must not take the tab down). Stopped,
  the run is answered once `again` has taken it back, `aborted`, or after 5 s without: work that never ends holds
  nobody. `ended(outcome)` once it is over, however. Why one hook here: a host that wrapped `run` missed the menu's and
  the forms' runs. **A form whose run has something ahead closes** as it starts, and its outcome is told as any run's
  (§4.10): it holds up no other command while a server answers.
- **`awaited(command, given, options)`**, the manager's option: whether something `given` names, not there yet, is on
  its way. A command whose part loads (§4.2.1) is then not refused as not found before it loads.
- **`cancellable`**: `false` on a command says that it cannot stop once it runs: `cancel` leaves it, and no part offers
  to. Any run can be stopped before its turn. Why on the run: a part that offers Cancel knows no command.
- **`activity(action)`**: the run of what an action names (§7) while it is in flight, as a state, whoever started it. It
  is the same run when the values its `about` names are (an eye's `['node']`: its next value is the opposite of its
  run's), without `about` when all are, completed as a run's (§2.5), `[]` any run of the command. Why not by the values
  given alone: a button with none would light for every run of its command, an eye for a slider's of the same node. A
  `quiet` run is none: one asked for so, or a gesture's (its key says where it stands, §4.8). A failure is not kept: it
  is told (§4.10), and stays where it is read. `stillRunning(id, values?)`: whether a press would be refused as the same
  again (§7), for a part inert meanwhile. Two questions, as a switch on its way is working and may be pressed.
- **A press is answered before its work** (`painted`, the manager's option; a page's `pagePainted`, dom §3): a press, a
  pick, a key or a form's run of a `commit` or an `output` is `queued` at once, in its place, and its turn comes after
  the paint too. Once: the paint is asked for at the press, and is over when a load or a run ahead took longer. Not a
  host's `run` (a script, an edit's send), a group, a held key's repeat, a `history` run, nor one beside the lane: it
  starts in the press itself, which it may need (full screen). No port, or nothing from it: nothing waits. Why: a run
  that holds the thread kept the page from showing that it was pressed. Why in the queue and not in the command: a host
  pairs a run with its own record as it turns `running`.
- A registration going away cancels and drops its runs, queued or running; they report to no one (§4.1).

### 4.8 Transactions

`CommandManager.transactions` (`transactions.ts`, headless): one person's edit of one key shows at once, is sent as the
latest value, ends as one step, and settles or rolls back. The keys are opaque here: an area's key function makes them
(`cell:<ref>/<path>`, `layer:<item>/<channel>/<field>`), and its read model lays the optimistic values over its
committed one (the host's overlay). Why on the manager: it owns the lane, the gestures and the outcomes, and every view,
the host and an agent reach it.

- **`begin(spec)`**: `key`, `read` (the authoritative value: `base` at begin, what a settle waits for),
  `send(value, { gesture, signal })` (a run with both), `equals?` (`Object.is`), `validate?`, `live?` (true),
  `background?`, `label?`. A `Transaction`: `update(value)`, `commit()`, `cancel(reason?)`, `value`, `committed`,
  `phase` (`open`, `committing`, then `settled`, `failed` or `cancelled`). `edit(spec, value)`: begin, update and commit
  in one (a click, a typed value).
- **One open per key**: a `begin` on a key with an open one commits the old one first (a second press). Its `base` is
  the old one's value while that one is open or committing (never a read from before it), so cancelling the second puts
  the first one's value back.
- **Pressed again on its way**, the second takes the first over, in its gesture: what the first has not sent is dropped;
  back at what the engine has, its send is stopped and nothing sent; else, or where it did not stop, the second's value
  is sent after it. So at most one step, and none where they end as they began. Why: an eye pressed twice is a change of
  mind, not two edits.
- **Painted before it is sent** (the manager's `painted`, §4.7): the first send of a gesture waits for the paint, and
  one after a send that took longer than a frame; the latest value goes. Quick ones go at once: a drag over a cheap
  command gains no delay.
- **`update` is synchronous**: the optimistic value is set in the flush of the input; with `live`, a send is asked.
  **One send in flight per key**; updates meanwhile replace the one queued value, sent when it resolves (latest wins: a
  drag at 60 Hz over a 200 ms run sends a handful, ending on the last). Not live: one send at commit (a command that
  re-makes its object). The sends are ordinary runs: the lane serialises them, the manager adds no lock.
- **`commit`**: `validate` judged on the last value only (an intermediate value, None mid-choice, is allowed), the value
  sent if it was not, the sends awaited, the gesture ended (`endGesture`, one step), then **settled** at the last send's
  end: the optimistic value goes and the read shows what the engine made of it (the value, or its normalised one). Why
  at the send's end: a host's read models move inside its runs, and a send the engine left unchanged moves no read, so
  waiting for a move never ended. The read is no more what the last send left (another run wrote it in between, a page's
  update): the value is sent once more. Compared with what was left, not with the value, which the engine may normalise.
- **A failure rolls back**: a refused or thrown send (mid-drag too), or a refused `validate`, ends it `failed` with the
  reason (`state(key).reason`, `failures`); what landed is put back to `base` within its gesture, which is discarded (no
  step); the optimistic value goes in one flush. **`cancel`** the same, `cancelled`, a released one too: its signal
  stops the send on its way; one that does not read it is waited for, the key saying `cancelling`, and put back.
  `outcome` resolves however it ended (a retire included: `cancelled`, never overwritten by a send that ends after).
- **History's Undo while one is open** cancels every open one first (its value put back, no step), waits for a released
  one (the step it then undoes; not a `background` one, whose fetch or computation runs beside the lane and ends as a
  later step: an undo never waits for a server), then moves: a `history` run waits for that, before its checks. Refused
  while the lane is busy (§4.7), it cancels none and waits for nothing; the lane is asked again after the wait. A
  command with `awaitsEdits` (a save) waits for every open one to end before it queues, so its read never holds a value
  half dragged and a last send never queues behind it.
- **`drop(is)`** ends the ones on the keys `is` picks, open or released, where what they edit is no longer there or is
  another under the same key (a document shown in place of another): `cancelled` at once, nothing more sent, the send on
  its way stopped (`isDropped(signal)`: one that wrote in several places puts none back), nothing put back, no step, the
  rest of the press nothing. Why not a cancel: its put-back would write the old value into what is there now.
- **`action(look, spec)`**: a toggle's key as an action (action §5): `on` at what was asked, `busy` while committing,
  `failed` until the next press, a press the other value. Why here: a switch, an eye and a menu's row of one key agree.
- **`field(spec)`**: a value's key as a field edits it (field §3), to spread on a slider or a `ColorButton`: `value`
  what was asked while an edit is open, `onChange`, `gesture` (a press to its release is one step), `busy`, `failed`.
- **The table**: `state(key)` (phase, reason; a failure kept until the key's next edit; while `committing` its `run`,
  for the progress, and `cancelling`; an open one is in the hand, not on its way), `under(prefix)` (any key of a subject
  open), `pending` (open and committing), `failures`, `idle(key?)`; for overlays `has(key)`, `optimistic` (the values by
  key), `value(key)`, `revision` (moves with every change of them). Settle and rollback change these in one `batch`.
  `retire` (the manager's) ends them all cancelled, sending nothing.
- **Amendment** (a public API, approved by the author, 2026-11-30): `CommandDefinition.awaitsEdits`.
- `latestWins(read)`: one read at a time, a call meanwhile reads once more after (the views' refreshes).

### 4.9 The catalogue

`catalogue(ctx?)`: every command as plain JSON (`CatalogueEntry`), listed or not, in the order registered: `id`,
`title`, `description` (its sentence), `category`, `effect`, `asks` (§2.1), `arguments`, `on` (§2.6), `reason` (why it
cannot run now), `listed`, `unloaded` (a stub that does not say what it takes: `load(id)`, then ask again, §4.2.1).

- **An argument** (`CatalogueArgument`): `name`, `label`, `description`, `kind` (the field's, a `custom` one's `type`),
  `value` (what a run left without it uses: the start of §2.5, else its default), `optional`, `hidden`, `format`, and
  what its type adds: `options`, a range, a group's or a list item's own `arguments`, a mapped or conditioned one's
  `variants` by name. `required`: a run without it is refused now (it says `required`, or its format or `check` names
  it), and then no `value`; one that starts empty and is not refused has a `note`: what empty means, only its words say.
  **`note`**: what the kind does not say, how to give it (a list of colors, a reference, an expression) or why it cannot
  be given as data (a file). So every argument can be filled, or says why not.
- **Making it changes no state**: nothing opens, runs, previews, loads or enters the recents. Lists of commands made
  from data are made first, as a search makes them (§4.2); a part not loaded is told by its stubs (§4.2.1).
- **It builds every command's params**: for a program that asks, once a question; no view calls it.
- A command whose `params` or `when` throws is told with the error as its reason; one whose `on` throws has no `on`.
- Why one list: an assistant, a script and a page elsewhere each need what can be run, with what, and whether now; a
  list of one's own disagrees with the menu the day after. Why data: it crosses to a model or another window as it is.

### 4.10 Who is told

- **A person's run is always told on `outcomes`**, once, whatever started it: the menu, a key, a button, or a view's own
  `run` or `group` with `origin: 'person'`; however it ended: `done`, `failed`, `cancelled`, `blocked`, one refused
  before it started included (`failed` with its `code`: `invalid` or `not-found` for values that do not fit, `failed`
  for a part that did not load). A group's outcome (§4.6) carries its first refusal's code and words; no code when the
  run ran and failed, which its host told. A view that runs one says what it did, never why it was refused: that is told
  already. Why: a press that does nothing and says nothing is a fault, and which control was pressed is no reason for
  silence.
- **A host's or a script's run is not**: its outcome is what the call returns, and only that. Why: who asked is there to
  read it; a page that runs a hundred commands is not a hundred messages to the person.
- **`open`** on an outcome: where it was asked shows it (the sentence, the menu's row), so a status line leaves it. **A
  gesture's runs** (a drag's, one at each frame) refused alike are told once, at the first, until `endGesture` or
  another gesture. Not told: a run inside a group (the group is), a dry run, a `quiet` run (a view's preview), an id
  that names no command (there is none to tell of), a held key's repeats after its refused press, a plain key refused
  with the focus outside the app's root (§6.1).
- `recents` keep the picks: the menu's, a key's (`open`), a part's (`press`, §7); never a `run`.

## 5. The command menu

`commands/command-menu` (`CommandMenu`; files: `command-menu.tsx` the shell, `search-box.tsx` the box, `list.tsx` +
`rows.tsx` the list, `sentence-mode.tsx` + `sentence.tsx` the sentence, `choices.tsx`, `options-fold.tsx`, `footer.tsx`
keys, `find.ts` + `find-mode.tsx` find (`find-load.ts` its load), `labels.ts` the words, `lazy-menu.tsx` a menu that
loads, `types.ts` the props and ports). Props: `manager`, `onClose`, `initial?`, `group?`, `placement?`, `anchor?`,
`values?`, `prefixes?`, `rowsOf?`, `assistant?`, `help?`, `direct?`, `forms?`, `fieldViews?`, `openIn?`, `find?`,
`findMode?`, `labels?`.

### 5.1 The shell and the list

- **A modal dialog over its positioned container** (a scrim fills it; what is behind stays visible for previews). Tab
  stays inside; closing gives the focus back to what opened it. The `done` outcome of its sentence's run closes it (not
  another command's: a key's, a host's, the run that opened it). Open, it holds `want()` (§4.2). Why a container, not
  the viewport: a host places it over the part of the app it commands. With `passThrough` the scrim takes no pointer
  (transparent; only the menu does): what is behind stays usable (a canvas turns) and the host closes the menu on a
  press outside it by its own rule (the Struct\* viewer's: viewer › Command menu). Not modal then: no `aria-modal`, no
  Tab trap; closing with the focus on nothing (the page's body: a press behind it took it) gives it back to the opener.
- **Its mark**: the dialog carries `data-msui-command-menu`, what a host finds the open menu by (§6.7). Why not its
  label: words are the app's to change, and another part may carry the same.
- **Placement**: `centred` (the default) wherever it was opened from, on its container, or with `within` on that
  element's rect (a stage; `centreOn`, `placeWhenLaid`, `place.ts`: after layout, never from a zero rect, again as the
  scrim resizes; 560 wide less 16 px gutters, 12 % down; its whole width below `narrowBelow`); `anchored` under `anchor`
  (its button), tied to it as every menu (popover §1: in the window, with it as it moves, closed as it goes; in sight
  all the while, for what is typed) and locked to `group` (⌫ does not go up past it). Why centred by default: a menu
  anchored to its button ends up too small. Which groups exist is the host's (a host shows a group only past a minimum
  of commands).
- **Its height** is its content's, at most 480 px, 76 % of the window and what is free under its top where it is (16 px
  kept where it stands clear of the sides), or beside its button. **The list ends at a row** (`listRoom`: as many whole
  rows as fit beside the menu's other parts, three at least; written on layout, again as the menu or what it is over
  changes size). Why: a row cut in half reads as broken, and a menu longer than its stage lost its keys.
- **What it was opened for** (`values`: `{ target: id }`) is offered to every command picked in it (§2.5), and its rows
  are judged with it (`when`'s `given`), so an app that opens the menu for an item writes nothing else.
- **Closing gives the focus back** to what opened it, else (it went: a run removed it) to the host's `returnFocus()`, so
  the host's keys still reach it. **An IME's keys** (`isComposing`) are never the menu's: Enter takes the composition,
  not a row or the run, and Escape ends it, not the menu.
- **One search box** (`SearchBox`), whoever lists under it, the commands or find: one input, a combobox that keeps the
  focus, the text and the caret as one takes over from the other; the highlight, its keys and what is said are the
  box's, and a list says what it lists (`use`: its name, placeholder, rows by key, what it says, its other keys). Rows
  are `option`s in a `listbox`, captions `presentation`; the input names the highlighted one (`aria-activedescendant`).
  The row the person went to stays highlighted, wherever it is, as rows come late or go; gone itself, the first is
  (never the row that took its place). The announcer (dom §7) says what a search found once typing pauses, every answer
  counted, those not shown included.
- **Browsing** (empty): Suggested (a priority above 0 now, §4.3), Recent, the top-level groups (Browse), then the
  ungrouped commands under their categories' captions; inside a group (a crumb before the input; ⌫ or ← on an empty
  input goes up, → on a group row opens it), its subgroups then its commands, a category one heading. Rows show the
  category only while searching (the captions say it while browsing). **Searching**: a direct alias first, then matching
  groups, then commands at any depth, the matched letters marked.
- **Rows** are 24px list rows (styles §4–5): the 12px icon in the slot at the inset (the head's 16px icon above it), the
  title (a UI label, never cut), the meta (a path, a reason, a count, a description: variable, in its own cell, cut
  after a whole word, whole in its tip while cut, styles §10; never over the title), the key as caps (`kbd` per key in a
  `kbd`). A command's or a preset's `thumbnail` (a painted preset) takes the icon's slot at the slot's size, so rows
  stay one height; its `description` is the meta when the row has no reason or path, and its accessible description (a
  preset's over its command's). **The detail line**: while the highlighted row does not show its description whole (a
  count, a reason or a path in its place, or cut: measured at once, again after the frame and when the list's width
  changes), the line under the list shows it whole, wrapped; the input's `aria-describedby` names it (not a live region:
  the option's own description is read already). Not left to a tooltip: the menu sits over the canvas, where a preset's
  preview draws, and a row's tooltip covered it. Picking a blocked row says why above the list. Rows are made again when
  the context changes, so a row's reason it cannot run follows the app while the menu is open; rows that stay the same
  keep their objects (and their nodes), and the same rows are the same list.
- **A toggle that is on** has a check after its title, in the accent, and `aria-checked` (§2.6). Why not in the slot:
  the icon there is how the row is known.
- **The highlighted row** goes to `manager.browse` (§4.5) once the person moved through the list (an arrow key, the
  pointer) since it was made (opened, a group entered, text typed): its count replaces its meta. Why: a list that opens
  is not a choice; a group's first row (a preset) previewed at once covered what the person was looking at. A group's
  shared argument shows as toggles under the head.
- **A screenful at a time**: rows render 24 at first, more as the list scrolls or the highlight passes them; a spacer
  keeps the rest's height. Not `VirtualList`: rows and captions mix, and the highlighted option must exist for
  `aria-activedescendant` without a layout pass.
- **The box's query is a frame state** (dom §3): keys faster than frames search once.
- **Prefixes and `?`**: a prefix's items replace the rows, each an own action (action §1: its reason in place of its
  `detail` and said on a pick, its state a check) whose `run` answers the menu (`{ text }` edits the line, `true` keeps
  it open), read again when its `changed` state moves (a lazy part that lands: no keystroke needed); `?` lists the app's
  help first when it gives one (`help`: opens its `HelpView`, the menu closes), the prefixes (picking one types it),
  then every command with a key.
- **Rows from plain text** (`rowsOf(text)`, the host's): a text that is itself something to act on (an id, an address)
  has its own rows, own actions as a prefix's, after a direct alias and the commands whose name has it at the start of a
  word, before groups and those of its letters elsewhere. Why: a command so named is as likely meant, letters in a
  word's middle or scattered are a chance likeness (an id's are in every long name). A row that is a guess (`isGuess`: a
  number that may be an id) is not highlighted until the person goes to it, and Enter alone does nothing then. At the
  top level only, never for a prefix's text; asked at every keystroke, so it answers at once and by the text alone.
- **The Ask row** (`CommandMenuAssistant`: `ready`, `propose`, `ask`, `setup`), only when the host gives one: ⌘↵, or ↵
  when nothing matches (it is then drawn as the default). A proposal opens its sentence filled in, under a line saying
  where it came from; nothing runs until Enter. Not ready: a quiet row to the setup.

### 5.2 Direct

Opened for one command (`direct`): Esc, and ⌫ past the sentence's start, close the menu rather than go back to the list;
the footer says which.

### 5.3 The sentence is the editor

- **The head is the sentence**: the command's icon in the slot, its title on the rows' text column, the fields as tokens
  a row tall, then ⌥↵ "Open in …" (the host's `openIn(command)`, else the command's `view`) and the run button
  (`action`, ↵). Why one row: a field is edited where it reads, not in an input away from it.
- **The caret is in the active field's token**: the one input moves into it (keeping the focus), sized to its text by a
  hidden copy. A token names its param, muted, before its value ("Source file"; a bare value never stands alone). Not
  active, its value is a button (named `label: value`); required and empty, only its name, dashed and italic, muted;
  optional and empty, its default, muted. A boolean named like one of its values ("on") says it once, by its value.
  Active, the input's placeholder is what the token reads as (a set value in the text's color: typing replaces it).
- **Moving**: a click on a token, Tab / Shift+Tab (§3.2's `tab`), ← / → at the text's edge (not past the first or last
  field), ⌫ on an empty input (`back`: clear, then the field before, then the list). Esc: the list (or close, direct).
- **The list is the active field's choices, always** (`invocation.choices`): the current one checked in the slot and in
  the accent; ↑↓ move, ↵ or a click takes (and moves on). One line above it: the field's error (an alert, with its hint;
  a `not-found` one in the warning tone), else the assistant's state or note, else the format's hint; under it the
  format's second control while it applies (a `Select` after its label: a language is picked once per query and the
  registry grows, styles §5, when a strip fits; a press keeps the focus in the input; a pick or Escape closes its list
  and gives the focus back to the input, the sentence kept: `Select`'s `refocus`, an Escape from the input the list's
  first). Under the list, the highlighted choice's `explanation`, wrapped. A slider's range is a row above the list
  (`Slider`, field §3: a drag is one edit, live once a frame, the value before it back on Escape, the menu kept). A
  press in the list keeps the focus in the input.
- **The Options fold** holds the params the sentence does not (`state.formOnly`): the concise `Expandable` (styles
  §8.5), closed by default; after its label how many differ from the defaults ("2 changed", `options.changed`), what
  differs on that text's tooltip. Its open state outlives a reshape (the form made again), and the control that had the
  focus has it again. Open, the form the app gives draws them (`CommandMenuProps.options`: `CommandOptions`, their
  params, values and `set`; `OptionsForm`, params §5, or its own): its edits go to `set` (so the run, the preview and
  `check` see them); made again only when the command reshapes. None given: no fold. Why given: the menu then loads no
  form.
- **Outcomes**: done closes the menu; a failure keeps the sentence with its error.

- **Below the choices**, the command's own form and the fold stand on the rows' text column under one line, whole up to
  half the menu's most (the choices give way), then scrolled.

### 5.4 Custom UIs

- **A command's own form** (`forms[id]`: `CommandFormView`: `fields?`, `options?: false`, `render(props)`), under the
  choices. While a field it names is active, no choices are listed (it draws them). `options: false` hides the fold (it
  draws those params itself).
- **A field editor by format** (`fieldViews[format]`: `CommandFieldView`), in place of the choices while a field of that
  format is active: `field`, `choices`, `set(value)` besides the invocation. Why by format: a picker (a color's
  swatches) serves every command with such a field, not one.
- **The input keeps the focus and the keys**: a view's `keys(handler)` sees each key first (true takes it); the rest are
  the sentence's. Edits go through the invocation (`set`, any param), `run()` is Enter.
- **Tab reaches what is below**: Tab on the last field (Shift+Tab on the first), nothing typed to take, moves the focus
  to the first (last) Tab stop below the choices (the own form's controls, the fold); past the last (before the first)
  it comes back to the input on the first (last) field. Controls with `tabIndex` -1 (tiles the arrows move among) are
  not stops. Nothing below: Tab stays the sentence's.

### 5.5 Footer

The keys for what is active (the list's, or the sentence's), as caps.

### 5.6 Find

- **Find sources** (`find?: CommandMenuFind`: `sources`, `pick(answer, source)`, `menu?(answer, anchor, source)`,
  `labels?`): a `FindSource` is `{ id, title, prefix?, hint?, check?(query), search(query, signal) }`; the search is the
  app's and answers one `FindGroup` (`{ id?, title?, answers, count? }`; `count`: how many there are when `answers` is
  only the first of them) or several, sync or a promise; a `FindAnswer` is `{ id, label, detail?, icon? }`. Why the
  app's: what a thing is and how a query reads (a name, a query language) are its.
- **With the commands** (`listed`): what is typed in the list asks these sources too; their answers come under the
  commands' matches, a caption each. The commands never wait; a count or "Nothing matches." is said once every source
  answered this text, until then `labels.searching`, and a source that failed is said with its error. Why a source opts
  in: one that is slow, costly or answers everything does not belong under each key.
- **A find mode**, by a source's prefix typed in the list (that source alone; the prefix removed, back to the list with
  the text), or opened for it (`findMode`: `true` every source, or a source's id; `initial` its query; a prefix typed
  still narrows to its source). **A state** given as `findMode` moves the open menu to find and back, the box empty (a
  command of the menu that sets it leaves the menu open); ⌫ on an empty box goes back and clears it, so the app can set
  it again. The box is the list's (its name `labels.find`, its placeholder the source's); under it one line: the
  source's `hint` while the query is empty or fine (its language), `labels.hint` ("Type to find.") only while it is
  empty, or the query's parse error (`check`) in the danger ink, the box's `aria-describedby`; empty, the line keeps its
  height; a parse error runs no search.
- **Values as rows** (`CommandDefinition.listValues`, a select param's name): the search lists one row per value of that
  param, "<command> · <value>" (the value's label), each opening the command with it. The rows are presets made from the
  options (`joined`: found only with the command's words, "place bel", never by "bel" alone; ids that no own preset id
  can equal), none for a value an own preset already sets (its `values`), read once per context, not per query. Picked,
  a row runs the command when no required field is left (as Enter in its sentence does), else opens its form with the
  value. The command's own row stays. Not a select, or params that throw: no rows. Why: the commonest argument of a
  command is one of a few values, and a person who knows it types it as a name.
- **Prefixes never shadow**: a find source whose prefix starts, or is started by, one of the menu's prefixes (`?` help
  included) is refused when the menu is made (`checkFindPrefixes`, an error naming both). Why: typed, one would open and
  the other could never be reached.
- **Each source on its own**: its answers show as they come, and until then those it gave to the query before, with no
  count (nor Show all): a number seen or said is this query's. One still searching after 300 ms says so on its caption,
  where it has answers from before or others answered. A search that throws, rejects or answers what is no group shows
  its message under that source's caption, in the danger ink, until the next query, and the other sources' answers stay;
  it is said after their count. Why: one source slow or down (offline, not built) must not blank the others.
- **The answers** under a caption per source or per group a source returns (the group's title, else the source's), each
  with its count (the group's `count` when it gives one, in what is said too); a group shows `FindMostRows` (8) rows,
  then a **Show all N** row that shows every answer given ("Show 50 of 1234" when there are more), the highlight staying
  at its place. None: `labels.nothing` where they would be (not beside a source's error), `labels.searching` there while
  a search runs with none shown; what is seen and what is said are one state. Why: a box that only goes empty reads as a
  search still running. Rows are the list's (`option`s of the box's `listbox`, the box names the highlighted one;
  captions `presentation`); ↑↓ move, Enter or a click picks (`pick`, then the menu closes); an Enter with no answer to
  this query under the highlight waits for the first, in the sources' order (none: nothing): never an answer to the
  query before. A row's menu (`menu`): its ⋯ (shown on hover and highlight; not a button inside the option, so a reader
  meets one control a row), a right-click, the menu key or Shift+F10 on the highlighted row, under the row. No `menu`:
  no ⋯.
- **Its code loads** (`find-load.ts`, about 6 kB) as a menu with sources opens, so it is there by the time find is asked
  for; asked for sooner, by the list too (`listed`), that is a search under way: `labels.searching`, an Enter kept for
  its first answer. A load that fails says so (`labels.notLoaded`), beside the commands in the list, and the next text
  tries again. Why: a menu of commands alone never pays for it.
- **Searching**: each search aborts the one before through its `signal`, and what an aborted one answers is dropped
  (only when the menu aborted it: a source's own `AbortError`, a timeout, is that source's failure). While a promise
  runs the announcer says `labels.searching`, then `labels.found(n)`, `labels.nothing` or, their errors, after the count
  where some answered. Escape with a query clears it, a prefix kept (still in find, whichever way it was entered); with
  none, Escape is the menu's (it closes); ⌫ on an empty box goes back to the list (not when opened for find alone).

### 5.7 Words

Every word the menu writes or says is a label: `labels` (`CommandMenuLabels`), find's in `find.labels` (`FindLabels`);
each given over its English default (`DefaultCommandMenuLabels`, `DefaultFindLabels`). Why two: an app without find has
none of its words. The commands' own words (titles, categories, reasons) are the app's already.

### 5.8 A menu that loads

`LazyMenu` (`opened`, a state; `view`, a `LoadOnce`; `label`, `onClose`, its child draws the menu with what was typed)
imports no menu, so an app's start is without it. From the open until its code is there, a field that is not seen has
the focus and takes what is typed; the menu starts with it, and closing gives the focus back to what had it before the
field. Escape closes it (not an IME's); a load that fails closes it, and the next open loads again. Closed, or its
viewer removed, while it loads, the focus goes back and nothing is drawn. Why a field: a press on a button that takes no
focus (Safari) leaves it in the field that had it, and the line went there.

## 6. Keys

### 6.1 `handleKey(event, mac?, { tell? }?)`

Runs a command's key from a keydown the host forwards while the menu is closed; true when it took the event.

- Ignored: IME composition, handled events, and a held key's repeats unless its command `repeats`. In a text field only
  ⌘/Ctrl chords without Alt run, and the field keeps its editing chords (exactly Mod+Z, Mod+Shift+Z, Mod+Y off macOS,
  Mod+A, C, X, V, Mod+Shift+V: paste as plain text, no other modifier; a `<select>` keeps none:
  `fieldKeepsChord(event)`, exported from `keys/keys` for a host that forwards keys itself); a part that steps (a
  slider, a radio, a tab, a tree row, an option, a menu item) keeps the arrows, Home, End, Page, Space and Enter, but a
  list's row not ← and → (its rows go up and down; one laid out across prevents what it takes), what scrolls sideways
  keeps ← and →, and an open menu or a list that floats every plain key (`partKeepsKey`, from `keys/keys`); any other
  letter is the keymap's, unless the part took it (a type-ahead prevents it). Why: a click on a row leaves the focus
  there, and the app's letters would stop working with nothing to see. The key is matched first, then its `code` when
  the key is not a plain letter or digit (⌥T is "†" on macOS). A refused command is a `blocked` outcome (§4.10). A plain
  key of one is not taken, and said only with `tell` (`handleKey(event, mac, { tell: true })`: the focus is in the app's
  root, as `rootKeys` asks), once a press; from the page's body it stays silent, and so does a key that moves or scrolls
  where nothing takes it (an arrow, Home, End, Page, Space, Enter: `isSteppingKey`). Why: in the app the key was meant
  for it, as a press of the button; on the page it may be the page's. Why public: two apps had copies of the field rule.
- **`repeats: true`** on a command: each repeated keydown runs it again (a step, a nudge). A repeat while its key's run
  before is in flight, its part's load included, is taken and dropped, and a refusal is said at the press, never at a
  repeat. A command with `params` never repeats: its key opens its form. **A repeat is its press's**: only the command
  that took the press (run or refused) is run by that key's repeats, so a held ⌘Z whose ⌘ is let go repeats as a plain Z
  that runs nothing. While the run is in flight the key is the command's whatever its `when` says (the run itself may be
  why it refuses), also one that `yields`: never left to the page nor handed on. Why off by default: most commands are
  one act per press, and a toggle held would flicker. Why dropped, not queued: a slow run would go on after the key is
  up.
- **The per-key index** (`KeyIndex`): commands by their key in lower case, made once per list of commands and keymap,
  each entry with its scope and context. A keydown looks up its key and code (an event's key lowered once per key, not
  per keydown), checks only the modifiers of the entries found, reads the target and its path only when a command is on
  that key, and reads the active contexts once; the hit is the index's entry. It allocates nothing warm
  (`contexts.quick.ts`). Whether a lazy contribution is stale is a count the registry keeps, not a walk of them. Why:
  every keydown in the app comes here.

### 6.2 Scopes

`scope` on a command: `global` (the default) works anywhere; a scope id works only while the key's target is inside an
element with that `data-msui-scope` (`ScopeAttribute`; read from the composed path, across shadow roots).

**Contexts**: a name the app turns on (`manager.contexts`, `KeyContexts`: `enter(id)` returns the leave, `active` the
active ones, the last entered first; one entered twice is active once and leaves at its last leave, keeping its place).
`context` on a command makes its key work only while that context is active. Why not a DOM scope: a context is not a
place; a key pressed over a panel still means the mode's. Why no expression language: a name on and off covers it, an
expression is the command's own `when`.

**Resolution**, among the commands on one key: element scopes nearest first, then contexts as `active` lists them,
global last, then the first registered. The first that can run takes it. A context's command that cannot run holds its
rank unless it `yields`: no later rank takes the key, but another command of its context that can run does; none can, it
is refused (a chord taken, `blocked`; a plain key left); a scoped or global one always hands on, and none taking it, the
nearest is refused. The status says only what ran. Why yield off by default: a context's key silently running the global
one surprises. Why scopes always hand on: a scoped command that cannot run never swallows the global one. A context left
while its key is held changes nothing until the next keydown.

### 6.3 The keymap

`manager.keymap` (`Keymap`), three layers, last wins: the command's `shortcut`, the app's (`setApp`), the person's
(`remap(id, chord | chords | null)`, `reset`, `resetAll`), saved through the host's `KeymapStore`. `null` removes a key.
**Several keys per command**: a layer's entry is a chord or a list (`camera.back`'s B and alt+←); `manager.shortcuts(c)`
is every key now, `manager.shortcut(c)` its first (what a menu's cap shows); each key runs it and indexes alone (§6.1).
The menu's row shows the first and "+N", every key in its caps' title; its keys list shows every one. What a store gives
back is checked (chords, lists of chords, and `null`); a store that throws keeps nothing. `chordFromEvent` records a
remap (none for a modifier alone, Tab, the platform's other modifier). Why lists in the layers and one `shortcut` on the
command: a command names its everyday key, an app or the person adds the rest.

### 6.4 Conflicts

`keymap.conflicts(commands)`: commands on one key in one scope and context, each key of a command apart, the one that
runs first (registration order); a scoped or a context's one over a global one is not a conflict.
`sharing(id, chord, commands)`: what a remap would collide with (same scope and context). `shadows(commands)`: a scoped
command's key a global one has too (inside the scope the scoped one runs first), or a context's (`context` set: while it
is active): not a conflict, said under the conflicts. Help names the one that runs ("only the first that can run takes
it").

### 6.5 Chords

A command's key is a `KeyChord`: how one is written, shown, compared and read back is keys §1.

### 6.6 Help and changing keys

`KeysModel(manager, { labels?, edits? })` (DOM-free): `listed` (commands with a key, those the person remapped or
cleared, the one being recorded), `areas` (the listed ones the search takes, by category, key scope and context, in the
order of their first command), `inContexts` (a key listed once: by a global command, or for a key no global command has
its first context's command, the contexts' commands on one of its keys, listed under it by that key only, the command's
other keys left in its own row, `shownKeys(c)`; none while changing keys, when every command has its row), `query` and
`matches(text)` (the search), `conflicts`, `keyless`; `setEditing`, `record(id, mode?)` (`change` replaces the command's
keys, `add` adds one), `recorded(chord)`, `cancel`, `clear`, `reset`, `resetAll`, and `said`: what the last change did
(with what a new key now shares), in `KeysLabels`' words. The same text again toggles a trailing no-break space (as
`StatusModel.spoken`), so a follower is told and the announcer says it again (Reset all twice). Why a model: an agent or
a test changes keys as the view does.

- **Edits** (`KeyEdits`): where a change goes, `remapped`, `remap(id, chords | null)`, `reset`, `resetAll`, optional
  `conflicts` (the one that runs first by the app's own rule). Default `keymapEdits(keymap)`, the person's layer. An app
  whose keys live elsewhere (a plugin's table) gives its own and feeds the result back as the app layer, so every view's
  keys follow; an edit may be async, and what it says is said once it holds. Why a port: one source of keys, never a
  copy in the keymap's person layer to keep in step.
- **Reserved chords** (`ReservedChords`, or `reserved`): keys the browser keeps (close, open or reopen a tab or a
  window, reload, the address bar, quit) never reach a page; recording one is refused, said (`KeysLabels.reserved`), and
  the recorder waits on. **Reachable** (`reachable`: id → sentence): a command that keeps a way in without its key (Help
  from the command menu) says so when its key is cleared or given to another command.
- **Bindings alone** (`bindings-view.tsx`, `BindingGroups({ groups })`): the list Help draws of an app's own bindings
  (`InputBindingGroup`), with no command manager, for a view whose keys and gestures are a table of its own. A binding
  is an action and its ways: the first (`input`, caps pressed together; `on`, where it works: "on data"), then `or`, one
  more as caps alone or several, each with its own `on`. A gesture is a way as a key is ("Shift Drag"). What it does
  keeps its words whole: the ways wrap beside it, and go below it where a narrow list has no room. Why apart from
  `HelpView`: a view with no commands loads none of their code.
- **The search** reads a command's title, aliases, category and keys as shown on either platform (`⌘Z`, `⌘ Z`,
  `Ctrl+Z`), an app's bindings by their action and input, a table by its rows and modes, and the app's prose through
  `matches`: one rule, `searchTakes` (a form's search: every word somewhere, any order, any case). Why not a third
  matcher: what finds a setting finds a key.

`HelpView({ keys, bindings?, tables?, global?, intro?, introMatches?, labels? })` renders it (one source: the model,
built over the app's manager with its `KeysLabels`, so what a change says is relabelled where it is made): the conflicts
first, the app's `intro` (shown while the search is blank, or as `introMatches` says), its bindings as tables by mode
(`InputBindingTable`: an input per row, a column per mode, a dash where it does nothing; a gesture whose meaning follows
the mode is one row) and as groups (`InputBindingGroup`), the keys that work everywhere, then the commands under their
area's caption with its scope ("Camera · on the canvas": the app's words, the labels' `scope`; default "in <id>") or its
context ("Recording · in Recording"), each key a cap, "or" between several; a global command's row names the contexts'
commands on its key ("Play · in Recording: Mark the take"), the shared key named when the row has others (none of them
implied to work in the context), each context by `manager.contexts.contextTitle(id)` (its registered title, else its
id). The contexts an app registers (`contexts.register([{ id, title, caption? }])`) are listed with their captions; none
registered, none. Tables and groups may be states (a behavior replaced draws again). The search narrows every part;
nothing taken says so, with Clear the search. "Change keys" shows Change, Add, Clear and Reset on a row; a recorder
takes every key but Tab (no chord: it leaves, and leaving cancels, so a keyboard user is never trapped; Esc cancels
too), `said` by the announcer (dom §7). "Give a key to…" is controlled: it names the keyless command while it is
recorded, its placeholder again after a key is taken or the recording is cancelled. Every word is `HelpLabels`'
(`DefaultHelpLabels`). It has no scroll of its own (a view's body is the one, styles §8.4); the search field is the
app's (a `ViewToolbar` over the scroll, bound to `keys.query`).

### 6.7 The keys of an app's root

`rootKeys(root, { commands, rungs?, menu?, content?, keep?, listen? })` (`commands/root-keys.ts`) routes every key of an
app's root and returns its Escape ladder (shell §4), disposed with it. A key it takes is prevented; one nothing took
goes on. An app writes no key routing of its own. Why: the order below is delicate, and each app's copy got another part
wrong.

- **The focus in the root**: an Escape runs the ladder (the app's `rungs`, then the open menu's), one a composition ends
  too; any other key, or an Escape no rung took, is the commands' (`handleKey`, §6.1; a plain key refused is said), but
  a chord the text field acts on itself (`fieldKeepsChord`).
- **The menu open** (`menu`: `open`, `close`, `command`): the keys are the menu's own, only a key of its command closes
  it. A press outside it closes it and does nothing else: the press and its click are held.
- **The focus on nothing** (the page's body): the keys are of the root that had the last press or focus, and stay its
  own when what had the focus goes (a row an undo removed) or is blurred, until a press or the focus is elsewhere on the
  page. None at the start, so of two apps on a page only the one in use answers. Why not only a press: a removed element
  sends no event, and the redo key was dead until a click. With the menu open, unless the last press or focus was
  elsewhere on the page, Escape is the ladder's, and Tab or the menu's key goes back into it (it is not modal). When the
  menu closed and what opened it is gone, its key opens it again, over the content too. A key taken here stops at the
  document: a listener on the window (a canvas's) never runs it twice.
- **`content`**: a selector of what reads its own keys (a stage's canvas). With the focus on nothing they are its own
  after a press on it or the focus in it, or while the pointer is over it; a press on it leaves the menu open (a drag
  turns the camera; what a click does there is the app's).
- **`keep(e)`**: the keys a host keeps, Escape too: neither run nor prevented, wherever the focus is.
- **What comes before**: whatever prevented the key: what has the focus (every JSX handler inside the root, before the
  ladder and the keymap: they are delegated to the root, whose listener `rootKeys` puts first; so the open menu's own
  Escape closes the menu alone, a tool stays), a field's edit (field §3), the dismissal rule's overlays, a field that
  claims its Escape, a ladder on a root inside this one (the shell's).

## 7. What a part shows of a command: an action

`CommandManager` is an `ActionSource` (action §2): a button, a menu's row, a toolbar's item, a status action or a rail's
item gives `{ command, values?, about?, label?, icon? }` and its part the manager as `source`.

- **What it says** (`resolve`, `follow`): the title and icon (or the action's own in their place), the first key after
  the keymap (§6.3), the `when` reason and the state (`on`, §2.6) for its values. Followed (`followAction`): the command
  registered or gone, the context, the keymap, the state, and what the `when` reads besides the context (`whenChanged`:
  whether a view draws, what the history can undo). A `when` that reads such a thing names it there, so an app never
  copies it into the context. Why: a menu asks `when` as it opens, a button stays on the page, and one greyed for a
  reason that has passed is worse than none.
- **At work** (§4.7, `activity`): `busy`, `progress`, and `again` unless a press would be refused as the same
  (`stillRunning`); its parts draw it (action §5).
- **A choice** is one command with a value each (`{ command: 'mode.set', values: { mode } }`), its `on` a state per
  value, made once.
- **A press** (`press(id, values?)`) is the person's run: it waits its turn in the lane as a `run` does (§4.7), beside
  other presses that wait or load, is kept in the recents, and told when it is refused or fails (§4.10), then or at its
  turn, whatever the part showed. Why: what a person pressed while something loads is still wanted when it ends.
  - A lane command that runs or waits with the same values, whoever asked, or one whose part still loads for the same,
    is refused ("X is still running."); with other values it waits (what is no plain data, a file, is the same only as
    itself). Why: a second press on a slow command would run it twice. Beside the lane each press runs (a step of the
    camera, twice). Undo and Redo: §4.7.
  - It asks in a form only where a value the command needs is left: none given and none it starts at, or one it starts
    at that it refuses; then it is a pick (§4.4). A given value it refuses fails the run and is said (§2.5). Why: a part
    names what it means; a form for it would ask what was answered.
- **Leads nowhere** (`offers?(given, ctx)` on the definition): whether what the values name is there (a view the app
  has); false, an action with these values is none, as one of a command nobody registered. A control with a `run` of its
  own asks `manager.offers(id, values)` before it is drawn. Asked again with `whenChanged`. Why not `when`: a reason
  greys what may come back; what an app left out never does.
- **None registered**: nothing drawn, so an override that removes a command takes its buttons and rows. Why: a part
  repeats no command's logic, and keys, overrides and enablement apply everywhere at once.
