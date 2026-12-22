# `@molstar/ui`: components, forms, elements

Paths are under `packages/ui/core/src/` unless they start with `struct/`, `seq/` (under `packages/`) or `dense/` (the viewer source of an app with more than one canvas and long lists, "the dense app").
Lines are source only, tests and stories left out. Nothing was run. Contrast is calculated from the tokens, not measured on a screen.

Each module is judged by two tests: can an app of another domain take this part alone, and does the part know any app's words, defaults or concepts?

**In short.** Most of the area is used and free of any domain. Five things stand in the way:

1. Only one control, the forms' number slider, has a press, a release and a cancel. Every other dragged control leaves its app to build that (§1).
2. Cut text has two looks and no rule for which words go first (§2).
3. A form row cannot carry a handle, a fact or "several values", so two apps wrap it (§1).
4. Several parts cannot be taken alone: a tree brings the shell, a drop-down brings the commands' key code, a form brings the legend and the tree (§0.1).
5. About 2,300 lines (tabs, grouped list, settings view, inline HTML) are used by no app, and about 1,600 more are one app's brand or words (§0).

## 0. The modules

S = Struct*, Q = Seq*, D = the dense app, E = extensions, L = the library itself.

| Module | Lines | What | Used by | Verdict | Why |
| --- | --- | --- | --- | --- | --- |
| caption | 79 | a small heading over a group | L | keep | |
| choices, radio-group, even-columns | 401 | a few options as buttons | S (1 file), L | keep | colour picker, swatches and strip stand on it |
| color/color-picker | 486 | colour field and picker | S, D, L | keep, add the press (decision 4) | only `onChange` today |
| cut-text | 152 | end or middle cut, measured | L (1 caller: `status/selection-summary.tsx:125`) | keep, make it the one rule | every other part cuts by its own CSS |
| expandable | 450 | folding section | S, D, L | keep | |
| histogram | 330 + css | bars over an axis | S, L | keep | |
| iso-level | 288 | level markers on a histogram | S (volume view) | keep | usable by any app with a histogram, once σ is not the default (§0.2) |
| transfer-function | 788 | curve editor | S (volume view) | keep, add cancel | as above |
| icon | 178 | icons | all | keep | Seq* reaches into its generated files, §1 |
| layer-row, layer-list-model | 431 | a painted layer's row and list | S only | **move to Struct\*** | its words are one app's: transparency, emissive, substance |
| legend | 666 | keys, ramps, help | S, L; D and Q wrote their own | keep, extend | three legends, §2 |
| list (grouped list, fold, parts, layout) | 1,522 | list in groups, windowed | **stories and tests only** | **remove** | apps use `Tree`, `VirtualList` or `Expandable` |
| logo: glass, marks, wordmark | 1,180 | the Mol\* brand | S; L only through splash | **move to Struct\*** | a brand is an app's |
| logo/theme-change | 47 | calls back when the theme changes | D (3 files), L | move to `styles/` | not a logo |
| markdown | ~635 | text to DOM | S, L | keep | |
| markdown/inline-html | 85 | a small safe HTML subset | **tests only** | remove | no static or dynamic import found |
| meter | 208 | a filled bar with a count | D | keep | generic |
| params: form, rows, fields, folds, list, place, wrap, search, presets | ~3,900 | the form over params | S, D, E | keep | |
| params/extra-controls | 780 | `Row`, interval, vector and others | S, D, E | keep, **split** `Row` out | the row every app needs hides among special controls |
| params/number-field, number-input | 300 | one number | D (9 files), L | keep | Struct* writes numbers as text fields instead, §5 |
| params/help, labels, editors, checklist, multi-select | ~600 | parts of the form | S, D, L | keep | |
| playback, timeline-row, models | 3,762 | transport, timeline, steps | S; D uses the timeline only | keep | |
| reorder | 563 | drag to reorder, both axes | S, D, L | keep | |
| scroll-area | 376 | the overlay scroll bar | S (1), D (11), L (16) | keep, make it the only bar | §2 |
| select, floating | 1,198 | drop-down | S, D, E, L | keep | |
| skeleton | 228 | loading shapes | S (1) | keep | |
| splash | 57 | the brand on an empty stage | L (`stage/glass-empty-mark.tsx`, itself used by S only) | **move with the logo** | as above |
| swatches | 364 | colour tiles | S, D, L | keep | |
| table | 1,082 | sorted, windowed table | D (1) | keep | generic |
| tabs | 556 | tab strip in a view | **stories and tests only** | **remove** | the shell has its own tabs |
| text-input | 136 | text field | S, D, L | keep | |
| tree | 2,272 | tree, move, paint | S, D, E | keep | |
| virtual-list, list-window | ~720 | windowed rows | S, D, E, L | keep | |
| virtual-list/recycled-list | 379 | rows reused while scrolling | L (the log) | keep | the log is long and live |
| zoom | 564 | pan and zoom a drawing | D | keep, add a slot | §3 |
| elements/ui-element | 34 | custom element base | S, D | keep | |
| forms/params-form, paths, labels | 725 | the form's model | S, D, E, L | keep | |
| forms/flat-fields | 178 | a command's arguments as fields | L (commands) | move beside its users in `commands/` | one user folder |
| forms/settings-view | 159 | Settings with a search | **stories and tests only** | **remove** | it is a whole app view; apps compose theirs from `searchParams`, `Expandable` and `ParamsForm`, as both do |

### 0.1 Parts that cannot be taken alone today

"Brings along" counts the source lines a part loads, without the DOM runtime and generated files, found by following its imports (types left out).

| Part | Its own lines | Brings along | What it should not bring | The cut |
| --- | --- | --- | --- | --- |
| `Tree` | 830 | ~5,500 | the shell's view frame (690), through one row component: `tree/row.tsx:11` imports `ViewRow` | move `ViewRow` and `SwitchRow` from `shell/view-frame.tsx:480,548` to `components/row` |
| `Select`, `Popover`, tooltips, menus | 598 for `Select` | ~1,900 | the commands' key code (364): `toolbar/caption-name.ts:9`, `context-menu/menu-level.tsx:29` | move `commands/keys.ts` to a small `keys/` with its chord type. It only reads and writes key names |
| `ParamsForm` | 167 | ~9,900 | the legend, the tree's eye drag and the context menu: `params/help.tsx:16` → `legend/legend.tsx:22,24` | the form takes what draws a legend as a prop; `LegendView` moves beside `Legend` |
| `ParamsForm`'s search and transactions | 155 | – | `commands/match.ts` (75) and a type from `commands/transactions.ts` | move word matching to `util`; the form declares the small transaction interface it needs |
| `Row` | in 780 | ~4,200 | every special control and the colour lists | its own file (decision 3) |
| `Legend` | 404 | ~2,700 | the tree folder and the context menu | `paint.ts` becomes a part of its own; it already imports nothing of the tree |
| Timeline row | 770 | ~5,300 | the bar, step cards and markdown: `timeline-row.tsx` imports `playback.tsx` for a button and a lead | split `playback.tsx` (726) into bar, step card and shared pieces |
| `TransferFunction` | 588 | ~3,900 | the presets button of the forms: `transfer-function.tsx:35` | presets become the caller's child |

Already easy to take alone: reorder, zoom, scroll area, virtual list, meter, markdown, histogram, colour picker, swatches, number field, text field, expandable, cascade, icon.

`param-definition` comes from `@molstar/core`, which the package depends on. A form built on it is fine for a library that depends on core only. The fields themselves (`NumberField`, `TextInput`, `Select`, `ColorPicker`) do not need it.

### 0.2 An app's words and defaults inside the library

| Where | What | Then |
| --- | --- | --- |
| `layer-row/layer-row.tsx:35-37`, `layer-list-model.ts:56-69` | transparency, emissive, substance, "glow", "material" | the module moves to Struct\* |
| `histogram/histogram.tsx:52,133` | units are σ or absolute, and σ is the default | the caller gives the units; absolute is the default |
| `logo/*`, `splash`, `stage/glass-empty-mark.tsx`, the `--msui-logo-*` tokens | the Mol\* brand | move to Struct\* |
| `icon/icon.ts:15`, `shell/rail-view.tsx:390` | a `molstar` icon, and the rail falls back to it | registered by the app (`registerIcons` exists); the rail falls back to a plain icon |

A search for structure words (atom, residue, chain, density, trajectory and the like) in the rest of the area found none in code.

## 1. What the apps built beside the library

**A drag that is one undo step.** Only the forms' number slider begins, commits and cancels (`components/params/params-fields.tsx:331-352`). `IntervalControl` is given the same binding and never uses it (`components/params/extra-controls.tsx:410-497`): each frame of the drag is its own edit.

| Who | Where | What it does instead |
| --- | --- | --- |
| Struct* | `struct/viewer/src/views/scene/scene-inspector-view.tsx:235-269` | catches every press on the inspector and guesses its end from window events |
| Library | `components/layer-row/layer-row.tsx:41-68` | the same trick again, and its own slider |
| Dense app | `dense/look/share.tsx:60-100` | its own slider, with the library's private class names |
| Dense app | `dense/volume-view.tsx:175-246` | a second one |
| Dense app | `dense/look/controls.tsx:470-560` | wraps the interval and finds its inputs in the DOM |

`type="range"` is written by hand in seven places in the library and two in the dense app.
*Needed:* a public `Slider` and an `Interval`, over a binding with its press, with a unit and a "several values" state.

**A form row.** `Row` (`components/params/extra-controls.tsx:54`) takes a label, a value, a note and an end.

- Struct* wraps it to add a class (`struct/viewer/src/views/field-row.tsx:22`), and adds a row with a select.
- The dense app wraps it to add test handles, hiding and an empty note (`dense/inspect-row.tsx`), and adds a read-only fact row.
- Read-only facts are drawn three ways: two different `<dl>`s in Struct* (`struct/viewer/src/views/export/export-panel.tsx:450`, the help view) and the dense app's row.

*Needed:* `data`, `hidden` and a changing note on `Row`; `ChoiceRow` and `FactRow` beside it.

**Whole words when cut.** `dense/fit-words.ts` (360 lines) measures text and cuts at a word. It finds the text by the library's private class names (`:126-154`, `dense/inspector-view.tsx:65`), so a rename in the library breaks it silently.
*Needed:* the rule in the library (decision 5).

**Eyes set by one drag.** `components/tree/paint.ts:62` does this. No app uses it; only the library's `Legend` does. The dense app has its own (`dense/eye-drag.ts`, 179 lines) because it differs in two ways: it applies the change during the drag, where the library applies it at the release, and it makes the column one Tab stop.
*Needed:* a live option and the single Tab stop. Struct*'s scene tree could then have both.

**Settings.** `struct/viewer/src/views/settings/settings-view.tsx` and `dense/settings.tsx` (536 lines) each build search, sections and forms. Both need rows that are not a form (switches with options, a list of keys), which `SettingsView` does not allow. The pieces are enough; the ready-made view is not needed.

**Export of a picture.** See §2.

**Icons in Seq\*.** `seq/viewer/src/legend-eye-dom.ts:8-10` and `header-icons.ts:8-9` import the icon's generated files.
*Needed:* a function that returns an icon element without JSX.

**A log row's entry.** `dense/log.tsx:38` finds the entry by comparing the row's words, since rows carry no id.
*Needed:* the entry's id on the row.

## 2. The same thing twice

| What | Where | Remark |
| --- | --- | --- |
| Two looks for cut text | "…": 23 rules in 17 style files. Fade: 26 rules in 13 files | `legend`, `expandable`, `action-footer`, `status-line` and the command menu's styles use both |
| Scroll bars | `ScrollArea`, and the browser's own bar in `shell/shell.module.css:469,1129`, the context menu `:54`, popover `:20`, select `:349`, markdown `:81,182`, `stage/stage.module.css:400` | also native: `struct/viewer/src/views/sequence/band-view.ts:40`, Seq*'s `mount-legend.ts:232`, three places in the dense app |
| Legends | the library's 666 lines; Seq*'s about 980 (`mount-legend.ts`, `legends.ts`, `legend-eye-dom.ts`); the dense app's 881 (`dense/tracks/legend.tsx`) | Seq* draws without JSX, so a shared one must be callable from plain DOM |
| Picture export | Struct*: `views/export/image-options.ts` (246), `export-panel.tsx` (625). Dense app: `export/plan.ts`, `options.ts` (219), `tab.tsx` (463), `preview.tsx` (145) | details below |

**Picture export.** The same sizes, print units (180 × 120 mm, 36–2,400 dpi), formats and largest side (32,767 px) are written in both apps. They differ by accident:

| | Struct* | Dense app |
| --- | --- | --- |
| The canvas's own size is called | Viewport | Canvas |
| Large sizes | `uhd`, `8k` | `4K`, `8K` |
| Smallest side | 128 px | 16 px |
| Print size is stored | in the unit shown, converted on a change | always in mm (simpler) |
| JPEG with HDR | yes | no |
| Crop | yes | **no** |

So sizes, units and formats are duplicated; the crop is not. Struct*'s crop is the only one and could be shared.

## 3. What is waiting, checked in the code

| Need | Today | Answer |
| --- | --- | --- |
| Cut at a word; the name kept, trailing words dropped first | true | decision 5 |
| A count or kind must not push the name out | true: a view's `.kind` never shrinks and its title does (`shell/view.module.css:72,99`); a row's trailing part never shrinks | decision 5 |
| One undo step and Escape for an interval | true | decision 4 |
| A unit on an interval or slider of one's own | true | decision 4 |
| Escape puts a half-typed number back | no: only an emptied field, and only with `onClear` (`components/params/number-input.tsx:168-178`); text fields always do | decision 4 |
| "Several values" in a field | true: the library has no such state | decision 4 |
| A number without a unit keeps empty room | true: the unit is always drawn (`components/params/number-field.tsx:79-87`) and is at least 12 px wide (`params-form.module.css:241-243`) | decision 3 |
| Handles (`data-*`) on a row | true | decision 3 |
| Own buttons among a drawing's zoom buttons | true: fixed content (`components/zoom/zoom-view.tsx:134-149`); the dense app sets its menu at a fixed distance | decision 8 |
| Timeline marks easier to press | true: 8 × 12 px (`components/playback/playback.module.css:292-300`) | decision 8 |
| Muted text readable on every ground | partly true, below | decision 8 |
| A log row's full text | already there: a side card on hover. Touch and keyboard do not get it | small, with the row id |
| An empty section's faint arrow in a tree | already there: `expandable: 'empty'` | none |
| Crop "written again" | not so: one app has it | decision 7 |

**Contrast, calculated** (4.5 is the promise in the styles spec, for text on a surface):

| Theme | Muted on a surface | Muted on the darkest control fill | Subtle on a raised surface |
| --- | --- | --- | --- |
| light | 6.1 | **4.49** | 4.5 |
| dark | 6.4 | **4.3** | **4.4** |
| blue | 6.3 | **4.2** | **4.3** |

The promise holds on a plain surface and fails slightly on active and raised fills.

## 4. Where the code and the written rules disagree

| Rule | Code |
| --- | --- |
| `styles/_spec` §2: cut text fades, no "…" | 23 rules use "…"; §10 of the same spec calls the cut an ellipsis |
| `styles/_spec` §2: the UI's own labels are never cut | `params-form.module.css` fades a long parameter label past the column's cap |
| `styles/_spec` §8.4: the settings view applies the rule | no app uses that view |
| `params/_spec` §2: a slider has a press, a release and a cancel | the interval's two sliders do not |
| `scroll-area`: everything that scrolls uses it | the native bars in §2 |
| `design/components.md` C4, C15: apps compose the grouped list and the tabs | none does |

## 5. What a person sees differ

| Job | Struct* | Seq* | Dense app |
| --- | --- | --- | --- |
| Long names | fade in rows, "…" in cards | "…" | whole words and "…" |
| Scroll bar | overlay in panels, native in the sequence band | native in the legend | overlay, native in three places |
| Undo after dragging a range | one step in the inspector, by the workaround | – | one step, by the workaround |
| Typing a number | text field in the volume view, unit beside it | – | number field |
| Facts | two list styles | – | form rows |
| Legend | library's | its own, compact with "+n" | its own card |
| Hiding many rows | one eye at a time | – | drag down the eyes |
| Export's own-size name | Viewport | – | Canvas |

## 6. Proposal

Line counts are estimates. All of it lands together, so the order is by what depends on what.

| # | Decision | Each app gains | Goes | Size | Risk |
| --- | --- | --- | --- | --- | --- |
| 1 | **Take the parts apart.** The eight cuts of §0.1 | a third app takes a tree, a select or a form without the shell, commands or legend; smaller first loads | few lines; many imports change | medium | low: moves, checked by types. Add a lint rule: `components` and `forms` import nothing from `shell`, `stage` or `commands` (the command menu and command button move to `commands/`) |
| 2 | **Remove, and move what is an app's.** Remove tabs, grouped list, inline HTML, settings view. Move layer row, logo, splash and the empty glass to Struct\*; theme-change to `styles/`; flat-fields to `commands/`; σ no longer a default | less to learn and test; no brand or domain in the library | ~2,300 of source removed with about 3,000 of tests and stories; ~1,600 moved | small | low: all of it is v6 only |
| 3 | **One form row.** `Row` in its own file with `data`, `hidden` and a changing note; `ChoiceRow`, `FactRow`; no room for a missing unit | S and D drop their wrappers; facts look alike | ~200 | small | low |
| 4 | **One drag for every field.** Public `Slider` and `Interval`; begin, commit and cancel also on colour, swatches and transfer function; unit; "several values"; Escape restores a typed number | S: no press-catching. D: three own sliders gone. All: one undo step per drag | ~350 | medium | medium: undo changes; test by keyboard, touch and lost pointer |
| 5 | **One rule for cut text.** Whole words, then "…"; the name yields last. One helper for rows, headers, status and cards | one look in all three; D's fitter gone | ~360, and most of 49 style rules | large | medium: measuring in long lists needs a time check |
| 6 | **One scroll bar.** Popover, menu, select, stage and bands use `ScrollArea`; a sideways fade added | the same bar everywhere | ~60 | medium | medium: menus place themselves by their scroll box |
| 7 | **Picture export as parts.** A DOM-free module (sizes, print in mm, formats) and Struct\*'s crop as a component, each usable alone. "Canvas" for the canvas's own size; the smallest side is the caller's | S: simpler print. D: a crop if wanted | ~400 | medium | low |
| 8 | **Small gaps, and the legend.** A slot in the zoom buttons; timeline marks at least 16 px; ids on log rows; live eye drag with one Tab stop; muted text at 4.5 on every fill; an icon without JSX. The legend's parts (entry, ramp with ends, compact line with "+n") made plain DOM functions | S: eye drag. Q: no private imports. D: workarounds gone | ~250; up to 1,200 more once Q and D use the legend's parts | medium; the legend large | low; for the legend high, as Seq\*'s is drawn for speed: measure before replacing it |

**Order:** 2, 1, 3, 4, then 7 and 8, then 5 and 6 together. 2 goes first so nothing is taken apart that is about to leave. 3 needs the row file of 1. 5 needs the moved `ViewRow`. The legend goes last.

**A big visible change:** only 5. Every long name in Struct\* would end in "…" where many now fade. I propose "…": it shows that something is missing, and a fade can look like the end of the word.

**Depends on another area:** 1 (`commands/keys`, `ViewRow` in the shell, the command menu); 2 (the stage's empty mark, the rail's icon); 5 (shell headers, status line, stage cards, menus); 6 (popover, context menu, shell, stage); 8 (log view, tokens).

## Not read

- Only skimmed: the inside of the tree's move, reorder, playback bar and steps, transfer function, histogram, markdown, select, table, the logo's glass, and the forms' folds, list, search and presets.
- Tests and stories: only to see who uses what.
- Specs: the styles and params ones in part, the others hardly.
- The extensions' own views: only their imports. Apps and examples: searched for inline HTML only.
