# Commands, status, selection, history, log, and the floating parts

Read by code only: no test, build or app was run. Paths are under `packages/ui/core/src/` unless they start with `struct/` or `seq/` (both under `packages/`). Files of the dense app are named without their folder. "Used by" counts real source, not tests or stories, over `packages/`, `apps/`, `examples/` and the dense app, dynamic imports included.

## In short

- **The biggest finding: the library has a command layer, but the parts a person presses do not know it.** A toolbar button, a menu row, a status action and a footer button each take their own title, icon, key, reason and `run`. So each app writes that link by hand, each in its own way. The library's own answers are barely used: `CommandButton` and `commandItems` by nobody, `commandItem` by one file, which replaces its label, icon and run.
- **Seq\* has no command manager.** It borrows the `CommandDefinition` type and keeps its own runner, key matching, key conflicts, change kinds and keys panel.
- **Taking a part alone**: the models and the small controls pass. Four views need the whole shell file, the command menu brings every form control, and the status line looks for the stage by itself.
- **App words**: none in the area's code. A few are left in comments, plus `canvas` and `panel:` in the keys help.
- **Small true bugs**: a preset's values are dropped; the search ties a whole word with scattered letters; "nothing found" is never shown; a route menu can leave a key listener behind; two copies of one key function disagree.

## Can a third app take it alone?

Counted from the imports that run (types left out). Every view also needs the DOM runtime (about 4,400 lines), icons and base styles; that is fair and not counted against it.

| Part | What it forces along | Passes |
|---|---|---|
| `keys`, `match`, `escape`, `lazy-runs`, `validate`, `keymap`, `transactions` | nothing, or `keys` | yes |
| `history-model`, `log-model`, `list-selection`, `pick-path`, `routes` | nothing, or a small helper | yes |
| `status-model` | `log-model` (298) | yes |
| `CommandManager` | the open command, queue, groups, transactions; core's param definitions. 4,900 lines, no DOM | yes, as one whole |
| `button`, `tooltip`, `segmented`, `action-footer`, `dismiss` | nothing of note | yes |
| `popover`, `toolbar` | `components/select/`, for `floating.tsx` | almost: the file is in the wrong folder |
| `log-view`, `history-view`, `help-view`, `task-list` | **`shell/view-frame.tsx`** (605), which brings the context menu and its routes. All for `ViewRow`, `ViewEmpty`, `ViewToolbar`, `ViewHeading` (`log-view.tsx:17`, `history-view.tsx:17`, `help-view.tsx:14`, `task-list.tsx:16`) | **no** |
| `command-menu` | **17,000 lines**: `options-fold.tsx:22` imports `ParamsForm`, so all the form controls, the colour picker, the legend and the tree come too, even for a list of commands | **no** |
| `status-line` | looks up `data-msui-stage` and `data-msui-stage-canvas` to give the focus back (`:138-140`), and sets a stage attribute (`:305`) | in code yes, in knowledge **no** |
| `selection-summary` | opens its menu above if it finds `data-msui-stage-row` (`:232`) | same; `menuSide` is there already |
| `help-view` | knows the scopes `canvas` and `panel:…` (`:75`) | **no**: the app should name its scopes |
| `history-view` | knows origins such as "A linked view" (`:24-38`), replaceable | almost: keep person and script, the rest from the app |
| `history-commands` | fixed ids `edit.undo`, `edit.redo` (`:11`) | almost: ids as an option |

## The modules

Lines are source without tests, stories and styles.

### `commands`

| Module | Lines | What it does | Used by | Verdict | Why |
|---|---|---|---|---|---|
| `manager` | 909 | registry, opening, running, outcomes, keys together | Struct\*, dense app, library | keep; add a catalogue, one path for values | Seq\* should have it too |
| `types` | 481 | command, field, result, options | all three | keep | |
| `registry` | 282 | commands, groups, owners, late making | library, Struct\* (types) | keep | |
| `query` | 204 | what a text finds, in order | library, Struct\* (a type) | keep; change the tie rule | need 5 |
| `match` | 75 | fuzzy score, marks, row search | library, Struct\* | keep; rewrite `fuzzyScore` | need 5 |
| `run-queue`, `group`, `transactions` | 161, 358, 485 | one lane, groups, gestures | library; `transactions` by Struct\* and the dense app | keep | |
| `lazy-runs` | 89 | whole definition now, its run later | Struct\*, dense app | keep; make it the rule for late parts | findable before it loads |
| `keymap`, `keys`, `contexts`, `escape` | 471, 364, 77, 185 | keys, chord rules, contexts, Escape order | `keys` all three; `escape` Struct\*; `keymap` Struct\* and the dense app; `contexts` library only | keep; `keys` takes in the menu-key test | that test is written about 15 times |
| `keys-model` | 406 | the table of keys | Struct\*, dense app | keep | |
| `help-view` | 543 | its view | Struct\*, dense app | keep; move to `components/` | the one view in a DOM-free folder |
| `invocation`, `invocation-model`, `invocation-state`, `sentence`, `tail`, `format`, `browse` | 336, 445, 93, 318, 135, 45, 115 | an open command as a sentence | library | keep | |
| `validate` | 224 | checks arguments | Struct\*, dense app | keep | |
| `items` | 85 | a command as a menu row | dense app (one file) | keep; becomes the one action shape | right idea, too weak to use |
| `index` | 114 | barrel | two bundle measures | remove | nobody imports it |

### `status`, `selection`, `history`, `log`

| Module | Lines | What it does | Used by | Verdict | Why |
|---|---|---|---|---|---|
| `status-model` | 414 | messages, tasks, chips | Struct\*, dense app | keep; a waiting time for tasks; remove chips | nobody calls `setChips` |
| `status-line` | 529 | message, task pills, chips | Struct\*, dense app | keep; pressable pills; the stage out; remove `StatusChips` | |
| `status-labels`, `fit-compact` | 55, 57 | words; icon-only when tight | library | keep | |
| `task-list` | 100 | tasks as rows | Struct\* | keep; off the shell | the dense app wrote its own |
| `selection-summary`, `selection-bar` | 289, 36 | the selection in words, its actions | bar: Struct\*; summary: dense app, the stage's line | keep; the stage out | one content, two frames |
| `list-selection` | 256 | click, Shift, Mod in a list | library, dense app | keep | |
| `pick-path` | 156 | a pick's ladder, wider and narrower | the type by the library; the class by stories only | keep the type, remove the class | both apps hold their own path |
| `history-model` | 1167 | undo stack | Struct\*, Seq\*, library | keep | |
| `history-view` | 610 | the steps as a list | Struct\* | keep; off the shell | |
| `history-commands` | 82 | undo, redo as commands | Struct\*, library | keep; ids an option | |
| `log-model`, `log-view`, `log-icons` | 327, 387, 20 | log and its list | Struct\*, dense app | keep; off the shell; one entry read whole | |

### Components

| Module | Lines | What it does | Used by | Verdict | Why |
|---|---|---|---|---|---|
| `command-menu` (12 files) | 2,659 | list, sentence, find | Struct\*, dense app | keep; split so that forms are handed in; one text box; words as labels | |
| `context-menu`, `menu-level` | 466, 640 | a menu and its flyouts | all three | keep; placed by `Floating` | |
| `routes`, `menu-routes` | 192, 307 | menus by what is under the pointer | Struct\*, dense app | keep | |
| `popover`, `dismiss`, `scale` | 68, 269, 17 | a card, closing rules, scale | Struct\*, dense app; `dismiss` library | keep; take in `select/floating` (242) | it serves menus and cards |
| `tooltip` | 394 | one tip a root | Seq\* directly, the shell for the others | keep | |
| `toolbar`, `caption-name` | 645, 33 | a bar with menus | all three | keep; items may name a command | |
| `breadcrumb` | 204 | a path that folds | dense app | keep; its menu takes the button as anchor | |
| `action-footer` | 187 | Apply, one more, info | Struct\*, extensions, dense app | keep; use `Button` | draws its own four |
| `button` | 314 | button, overlay button, a row of actions | all three | keep; `ActionToolbar` to `toolbar` | a second toolbar in the button's file |
| `command-button` | 96 | a button for a command | nobody | merge into `Button` | |
| `pending` | 78 | busy by key | Struct\*, an extension | keep | |
| `segmented`, `strip`, `narrow`, `fits`, `select-load` | 23, 195, 146, 68, 45 | one of a few | Struct\*, extensions, dense app | keep | |

## 1. Built beside the library, or around it

### Struct\*

| Where | What it does | What the library would need |
|---|---|---|
| `struct/viewer/src/viewer.tsx:566-745` | about 170 lines of keys and presses around the open menu. It finds the menu by `[role="dialog"][aria-label="Commands"]` (:636, :708), so a translated name breaks it | the menu, not modal, owns its outside press and focus; a viewer's keys as one function |
| `struct/viewer/src/views/menu/menu-view.tsx:29-131` | a stand-in text field while the menu's code loads | a lazy command menu that does it |
| `struct/viewer/src/views/menu/menu-model.ts:105, 158, 166`; `struct/plugin/src/commands/menu-values.ts` | opens a menu with values, by a hidden map for rows that run at once | values reaching every command (need 1) |
| `struct/viewer/src/stage.tsx:73-90, 107-140`; `views.tsx:290-532` | each toolbar part names a `command`, then repeats its title, icon, pressed state, reason and run | a toolbar item that names a command |
| `struct/viewer/src/views.tsx:297, 346, 457` | keys written as text: "Clear focus (Esc)", `M`, `mod+E`. A key edited in Help makes these wrong | the key read from the keymap |
| `struct/viewer/src/views/selection/selection-bar-view.tsx:212-220, 288-294` | `M` is a key outside the keymap, with its own test for text fields (another at `viewer.tsx:572`) | nothing: give the command that key; `isEditable` is in `dom/events.ts` |
| `scene-view.tsx:65,119`, `scene-other-rows.tsx:409`, `measure-view.tsx:147`, `snapshots-view.tsx:139`, `particle-view.tsx:82` | menus opened at a point worked out from a button, so the button is not marked open | `openMenuBelow` is there; it should find its own root, which nine places look up by hand |
| `struct/viewer/src/status.ts:254-330` | holds a task back until it has lasted | a waiting time on `StatusModel` |
| `struct/plugin/src/commands/menu.ts:52-93` | a prefix whose part is not loaded: declared, "Loading…", then real rows | one rule for late commands and prefixes (need 3) |

### Seq\*

| Where | What it does | What the library would need |
|---|---|---|
| `seq/viewer/src/viewer.ts:831-850` | runs a command by a search through an array, with empty arguments; the place comes as the context | nothing: `CommandManager`, the place as an argument |
| `seq/viewer/src/bindings.ts:75-125, 341-366`; `input.ts:1397-1450` | its own chord type, reader, two matching rules, conflicts and list of keys that yield | the library has each (`keys.ts:215, 320`, `keymap.ts:45`, `types.ts:217`) |
| `seq/viewer/src/commands.ts` (184) | what each command changes, because "`CommandDefinition` has no such field". It has: `effect` (`types.ts:272`) | nothing |
| `seq/viewer/src/keys.ts` (154), `behaviors/keys-panel.ts` | a keys panel of its own | the keys table with its gestures, once it stands alone |
| `seq/viewer/src/toolbar.ts:38-80` | titles and icons of three commands by hand | a toolbar item that names a command |
| `seq/viewer/src/header-menu-dom.ts:45-60` | the header menu has no title | nothing: `title` is an option |

### The dense app

| Where | What it does | What the library would need |
|---|---|---|
| `catalogue.ts`, `command-args.ts` (292 lines) | every command as data, with its arguments and whether it can run | need 4 |
| `plugin.ts:858-884` | says why a pressed button's command could not run; the manager reports that for the menu and keys only | a person's run reported whatever starts it |
| `bar-middle.tsx:105-128` | takes `commandItem`, then replaces label, icon and run, since values are dropped | needs 1 and 2 |
| `key-words.ts` | a title with its key as it is now | a toolbar item that names a command |
| `still-hover.ts` (61) | no menu opens under a pointer that did not move | a pointer-rest helper |
| `canvas-menu.ts:393-419` | watches the whole document to close a menu that was taken away | a menu tied to its root |
| `menu-reasons.ts` (60) | a greyed row's reason, shortened, on the row | a reason on the row, wrapped |
| `status-line.tsx:36-68, 134` | a press on a pill opens the runs; pills restyled by `:nth-child` | a press on a pill; lines that wrap |
| `status.ts:245-290` | the same waiting time as Struct\* | the waiting time |
| `log.tsx` (170) | reads one entry whole, finding it by the row's text, as rows carry no id | an id on the row; an entry read whole |
| `command-menu.tsx:145-151, 197-212` | "nothing found" as a last source that throws, then recoloured | need 6 |
| `command-menu.tsx:218-226, 283-292` | Find, from inside the menu, closes it and opens it again a tick later | the mode as a state |
| `viewer-keys.ts:60-150` | keys by scope and with nothing focused | the same function as Struct\*'s |
| `export/tab.tsx:450-460` | its own Cancel under the footer | need 8 |

## 2. The same thing twice

| What | Where |
|---|---|
| A thing that runs: seven shapes | `CommandItem` (`items.ts:20`), `ContextMenuItem`, `ToolbarMenuRow`, `ToolbarItem` (`toolbar.tsx:80`), `ToolbarAction` (`button.tsx:229`), `StatusAction` (`status-model.ts:21`), `CommandMenuItem` |
| Placing a floating part: five | `select/floating.tsx:88`, `context-menu.tsx:255-290`, `menu-level.tsx:560`, `tooltip.ts:107`, `command-menu.tsx:41` |
| A chord for `aria-keyshortcuts` | `keys.ts:138` and `command-button.tsx:88`. The plus key is `Plus` in one, `+` in the other, where `+` separates keys |
| "Is this the menu key" | tree, table, list, legend, find, five files of the shell, the menu routes, two files of Struct\* |
| Is the text cut | `fit-compact.ts:11`, inside `tooltip.ts`, the dense app's log |
| The search box: field, arrows, highlight, spoken count | `list.tsx`, `find-mode.tsx` |
| Holding a task back | Struct\*, the dense app |
| A viewer's keys when nothing has the focus | Struct\*, the dense app |

## 3. The waiting needs, checked

| # | Need | Today | Answered by |
|---|---|---|---|
| 1 | A preset's values reach a command with no `params` | **True.** `manager.ts:431` calls `#runNow(command)` without the values; `#runNow` (:749) builds defaults only. A host's `run` does pass them (:647) | one place that builds arguments |
| 2 | Its row reads the preset's title alone | **True.** `rows.tsx:152` always joins both | an option on the preset |
| 3 | A command of a part not loaded can be found | **Half there.** `lazyRuns` registers whole definitions whose run loads later; both apps use it. Not found: commands a view registers as it mounts, or definitions that load late (`make` cannot wait) | the rule "a part registers stubs", plus a declared "Loading…" row |
| 4 | A command kept out of the menu is in a catalogue | **Half there.** `manager.commands` holds it, with `listed`. No reader gives its sentence, arguments and reason as data; `describe` (:622) says only whether it can run | a catalogue |
| 5 | A whole word ranks over scattered letters | **True.** By the formula, "settle" gives 19.82 to "Set the pick level" and 19.81 to "Settle copies apart". The sort drops the fraction (`query.ts:197`), so it is a tie. A letter at a word's start scores as much as one that continues a word | tiers: whole word, start, together, scattered |
| 6 | "Nothing found" is seen | **True.** `find-mode.tsx:129` only speaks it; :159 empties the line on screen | with 7 |
| 7 | A found group gives its true count, also aloud | **True.** All three count the rows given (:128, :197, :205) | `count` on `FindGroup` |
| 8 | The footer's second action works while busy | **True.** `action-footer.tsx:139` | its own `reason` decides |
| 9 | Late found rows inside the command list | **True.** The list cannot wait; sources are read in find mode only | one search box |
| 10 | A task's pill can be pressed | **True.** `status-line.tsx:434`: a `span`, its `data-task` empty | an id and `onTask` |
| 11 | No menu under a pointer that did not move | **True.** `toolbar.tsx:333-342` opens at once | the rest helper |
| 12 | A message's fade not held by such a pointer | **True.** `status-line.tsx:307` | the rest helper |
| 13 | No tip when the program moves the focus to a text field | **True.** `tooltip.ts:257-262`: a text field always matches `:focus-visible` | the same helper: was the last input a key |
| 14 | A route menu leaves no key listener | **True.** `menu-routes.ts:133`: only the menu's own close removes it | a menu tied to its root |
| 15 | A toolbar's menu follows its button | **Half true.** It follows resize and scroll (`floating.tsx:184-192`), not a button that moves afterwards | read the anchor again on the next frame |
| 16 | A menu's quiet text wraps | **True, other cause.** The menu has no greatest width: "as wide as its longest" (`context-menu.module.css:117-120`) | a greatest width |
| 17 | A log row read whole | **Half there.** A card beside the panel, but none where there is no room beside it (`tooltip.ts:176-178`) | an entry read whole |
| 18 | A row's detail never cut inside a word | A matter of look; the line under the list says it whole | the area of cut text |
| 19 | A header menu titled in Seq\* | Seq\*'s own: the option exists | |
| 20 | Escape closes a panel | The ladder exists (`escape.ts:135`); which panels are on it is the shell's | the shell's area |

Four mechanisms answer most: **one action shape** (1, 2, 4), **a pointer-rest and last-input helper** (11, 12, 13), **a floating part tied to its anchor and root** (14, 15, 16), **one search box** (6, 7, 9).

### What stands in the way of an assistant that drives everything

1. An action need not be a command: all seven shapes take a function, and nothing warns.
2. There is no catalogue. And `params` means two things: what a command takes, and that the menu must ask first. So a command that runs at once cannot say what it takes.
3. A command cannot say that it is on. A program cannot tell what a toggle would do.
4. The menu and keys report an outcome; a host's `run` only returns it.
5. The menu's assistant port gives one command, not several steps. Groups of runs exist (`group.ts`). No app uses the port.
6. Good already: `run` never throws; its outcome has a code, the field and a hint; there is a dry run; the caller is named.

## 4. Where code and documents disagree

| Document | Says | Code |
|---|---|---|
| `commands/_spec` §7 (:711-713), `items.ts:39` | values open the command for "the row it is for" | dropped without `params` |
| `commands/_spec` :386 | "until `CommandRun` has a parent (slice 2)" | no parent; and a plan inside a spec |
| `.scaffolds/ui/design/menus-and-selection.md:28` | a menu's row is a command row (`commandItem`) | no menu of any app is built so |
| `log/_spec` §3 | a cut row is read whole beside the panel | not where there is no room |
| `.scaffolds/ui/status.md` | slices 8 to 11 open | what they list in this area is in the code; two follow-ups on narrow pills are left |
| none | | `tooltip`, `popover`, `toolbar`, `button`, `segmented` have no `_spec` |

## 5. What a person sees

From code, not from a screen.

| Job | Struct\* | Seq\* | Dense app |
|---|---|---|---|
| A row's menu | no title | no title | titled with the row's name |
| A greyed row's reason | beside the menu | beside the menu | on the row, shortened |
| A "…" button while its menu is open | mostly not marked | not marked | marked in panel headers, not in rows |
| A button's key in its tip | fixed text | from its own table | follows the keymap |
| A message | in the stage's corner | spoken only | at the top centre |
| Pressing a running task | nothing | none | opens the runs |
| Running tasks as a list | in History | none | in a drawer of its own |
| A log row cut short | a card beside the panel | none | the whole entry under the list |
| Help for keys | the library's | its own panel | the library's |

In all apps the command menu is English only (`list.tsx:177-178, 247, 356, 456-463, 539, 590, 608`), as is the footer's "Set defaults" (`action-footer.tsx:107`). Find, status, log, history and keys take labels.

## 6. Proposal

In order of dependency, for one pull request. Deleted lines are estimates. Nothing here changes an app in a big way for its user; the largest visible change is Seq\*'s keys panel becoming the shared one.

| # | Decision | Gains | Deleted | Size, risk | Needs |
|---|---|---|---|---|---|
| 1 | **Every part stands alone.** `ViewRow`, `ViewEmpty`, `ViewToolbar`, `ViewHeading`, `RowMore` leave `shell/view-frame.tsx` for `components/`. `Floating` moves to `popover`. The command menu gets its forms handed in, so list and find come without them. The status line and selection take "where the focus goes" and "which side" as props, and the stage gives them. Help's scope names and history's origins come from the app | a third app takes the log, history, help or a plain command menu alone; Seq\* can afford them | about 50, mostly moves | medium; low, but wide import edits | shell, list and params areas |
| 2 | **The command core fixed**: values reach every command; a preset may use its title alone; ranking in tiers; `checked?(ctx)`; what a command takes, apart from whether the menu asks; a catalogue as data; a person's run always reported; stubs as the rule for late parts | the right command on Enter; an assistant reads one list. Struct\*'s hidden menu values and the dense app's catalogue and `press` go | about 250 in the apps | medium; low: no DOM, easy to test | |
| 3 | **One action shape**: `{ command, values?, label? }` or `{ label, run }`, in toolbars, menus, status, footer and `Button`. Title, icon, key, reason and "on" come from the command. The manager is handed in, so a toolbar still works without commands | Struct\*: four fields fewer a part, keys always right. Seq\*: its bar becomes a list of ids. Dense app: `key-words` and the wrapping go | 300 to 400, with `CommandButton` | large; medium, as it touches every bar | 2 |
| 4 | **One floating part** for menus, flyouts, tips and the anchored command menu. It ends with its anchor or root, finds its root, has a greatest width; a greyed row's reason wraps on the row | menus behave alike; nothing left behind; the dense app's watcher and `menu-reasons` go | about 300 | medium; medium: measure a menu's opening time | 1 |
| 5 | **Two input helpers**: "the pointer moved, or the last input was a key", for toolbar, tip and status; and a viewer's keys (menu open, nothing focused) as one function. `isMenuKey` in `keys` | nothing pops up unasked; most of Struct\*'s 170 lines, `still-hover` and part of `viewer-keys` go | 250 to 300 | medium; the keys half is high (the order of Escape) | the shell |
| 6 | **One search box for list and find**: true counts, "nothing found" on screen, late rows, the mode settable, all words as labels, a stand-in while it loads | Struct\* can add find with sources alone; the dense app drops its fake source and its reopening | about 250 | medium; medium: keyboard and voice | 1, 2 |
| 7 | **Status and log finished**: a waiting time, a pressable pill, lines that wrap, the footer's second action live while busy, an entry read whole. Removed: status chips, the `PickPath` class, the `commands` barrel | a person can follow a run and read an error in both apps | about 300 in the library, 250 in the dense app | small to medium; low | 1 |
| 8 | **Seq\* takes the command layer**: the manager, the keymap, `effect`, the shared toolbar items and keys table. The place under the pointer becomes an argument; gestures stay Seq\*'s | keys that can be edited, its commands in a host's menu, one help | 500 to 700 in Seq\* | large; high: its page weight (the manager is 4,900 lines before minifying) and its loose key matching. Measure the weight first; if it is too much, take `keys`, `keymap` and `effect` alone, which weigh little | 1 to 3; Seq\*'s area |

**What cannot be taken apart, and should stay so**: `CommandManager` with its open command and queue. The lane, the groups and the sentence share one state, and it has no DOM.

## Not read

- The bodies of `transactions`, `group`, `validate`, `sentence`, `tail`, `keymap`, `invocation-model`, `help-view`, `history-model`, `history-view`, `sentence-mode`, `choices`, `options-fold`, `strip`: only exports, comments or parts.
- Most style sheets, stories and tests.
- The `command-language` extension's menu prefixes; the older open work's plans in detail.
