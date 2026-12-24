# The UI library: how the apps use it, its base, and how independent it is

Nothing was run, built or looked at in a browser. What a person would see is read from the code and marked **(seen in
code)**. Paths: `ui/` is `packages/ui/core/src/`, `struct/` is `packages/struct/viewer/src/`, `seqv/` is
`packages/seq/viewer/src/`, `seqc/` is `packages/seq/core/src/`. "The dense app" is an app with several canvases on the
same library; its needs are stated without its paths. The measure for each verdict: parts are composable, and the
library is independent.

**In short**

- **Independence is close.** Outside itself the package imports only `@molstar/core`, and `react` for one unused folder.
- **Composability is not.** General parts live in `shell/`, so a tree, a list, a log or the key help loads part of the
  shell. Anything with params, the commands included, loads core's `ParamDefinition` with about 360 KB of source.
- **The apps differ.** Struct* is built from the library. Seq* draws its own legend, hover card, keys panel, badge and
  scroll bar, and shows the wrong accent in two themes.

## 0. Modules of this area

Lines are source without tests.

| Module | Lines | What it does | Used by | Verdict | Why |
| --- | --- | --- | --- | --- | --- |
| `dom/index` | 133 | the public door | Struct* 66 files, extensions 12, dense app 55, library 128, Seq* sources 0 | keep | Seq* imports the parts by path to stay small |
| `dom/scope`, `scoped`, `watch` | 279, 406, 683 | life, effects, updates | all | keep | |
| `dom/render`, `control-flow`, `element`, `view`, `host` | 615, 668, 146, 36, 33 | JSX to DOM, `Show`, `For`, `Dynamic` | all | keep | |
| `dom/frame` | 226 | one frame for reads and writes | all | keep | |
| `dom/work` | 375 | the scheduler's lanes and a public queue | lanes: library; `workQueue`, `createWorkQueue`, `latest`, `createLatest`: tests only | keep the lanes, remove the queue | no caller outside `ui/dom/` and tests |
| `dom/focus`, `tree-keys` | 334, 461 | roving focus, focus return, keys of a tree | library, Struct*, dense app | keep | Seq* writes its own roving focus |
| `dom/drag-escape`, `kept`, `motion`, `writes` | 86, 74, 85, 50 | Esc in a drag, kept nodes, motion | library | keep | |
| `dom/drop-target`, `long-press`, `events` | 73, 73, 42 | file drop, long press, events | Struct*, dense app | keep | `dragHasFiles` need not be exported |
| `dom/announce`, `probe`, `jsx-*` | 186, 23, 165 | screen reader words, test counts, JSX types | all; tests; all | keep | |
| `styles/foundations.css`, `reset.css`, `base` | 522, 213, 10 | tokens, `.msui-*` primitives, reset | all | keep, add tokens | §7 |
| `styles/registry` | 118 | `defineStyles`, adoption by root | Struct* 6, one extension, dense app, library | keep, take in "adopt while connected" | two apps keep an empty element for it |
| `styles/measure`, `transitions` | 112, 45 | text widths; end of a transition | library, dense app | keep | each imports upward (§1.2) |
| `testing/*` (7 files) | 575 | axe, gestures, popover helpers | the library's tests only (`./testing/*` is `null`, `package.json:539`) | open to the workspace | apps write their own |
| `react/*` (7 files) | 349 (+696 tests) | a view in React, hooks | nobody (sources, stories, apps, examples, docs searched) | remove | §7.6 |
| `components/logo/theme-change` | – | tells when the theme changes | `ui/stage/stage.tsx:27`, logo, dense app | move to `styles/` | not about the logo |
| `stage/canvas-ink` | – | ink for a background, a CSS colour parser | Struct*, library | move the parser to `styles/` | Seq* has a second one |

## 1. Independence and composability

### 1.1 What the package imports from outside

| Import | Where | Why | Verdict |
| --- | --- | --- | --- |
| `core/reactive` | 131 files | states, derived states, models | keep: it is the library's base |
| `core/util/param-definition` (values, not types) | `forms/flat-fields.ts:8`, `params-form.ts:9`, `params-paths.ts:7`, `shell/shell-commands.ts:7`, `commands/sentence.ts:12`, `components/params/params-fields.tsx:14`, `components/command-menu/choices.tsx:14` | what a form and a command's arguments are described in | keep in the params form only; everything else reads fields (§7.3) |
| `core/util/assets` | `components/params/params-fields.tsx:12`, `extra-controls.tsx:10` | the file and URL field | keep, inside params |
| `core/util/color` (the whole barrel) | `components/color/color-picker.tsx:10`, `layer-row/layer-list-model.ts:12`, `command-menu/options-fold.tsx:14` | the colour number | import `color/color`, as `canvas-ink` does: 25 KB, not 158 |
| `core/util` (the whole barrel) | `components/params/number-input.tsx:9` | `round` | import the one module |
| `core/task/util/scheduler`, `util/number`, `object`, `browser`, `html-entities`, `math/*`, `data/int` | about 25 places | small helpers | keep |
| `react` (optional peer) | `react/*`, 4 files | the bridge | goes with it |

### 1.2 What one entry loads

Source text without comments, by following value imports: an upper bound, and only for comparing entries. A bundler
minifies this and drops what it can prove unused. "Core" is what comes from `@molstar/core`.

| Entry | Library KB | Core KB | What makes it large |
| --- | --- | --- | --- |
| DOM runtime alone (`dom/index`) | 116 | 54 | nothing else: a clean base |
| Styles alone (`styles/registry`) | 120 | 54 | the whole DOM runtime, for one import (`styles/transitions.ts:7`) |
| One icon (`icon/icon`) | 148 | 54 | every Lucide icon in the set (22 KB, `icon.ts:11`) and the DOM runtime |
| One button | 162 | 83 | the DOM runtime and all icons |
| Context menu; select | 196; 212 | 87 | fair |
| Tree; grouped list; log; history; task list | 376; 358; 348; 351; 340 | 99–135 | **`shell/view-frame`** for `ViewRow` and `ViewEmpty` |
| Params form | 455 | 484 | `ParamDefinition`, colour lists |
| Commands without views (`commands/index`) | 167 | 431 | no shell, good; `ParamDefinition` through `forms/flat-fields` |
| Key help (`commands/help-view`) | 365 | 87 | `shell/view-frame` |
| Command menu | 585 | 484 | the params form for its options |
| Shell without the stage: the model | 217 | 77 | clean |
| Shell without the stage: the view | 730 | 87 | three stage parts, `shell/band-view.tsx:33-34`, `pane-label.tsx:15` |
| Stage without the shell | 248 | 115 | clean |

**Imports that go the wrong way**

| From | To | Fix |
| --- | --- | --- |
| `components/tree/row.tsx:11`, `layer-row.tsx:23`, `list/parts.tsx:15`, `log/log-view.tsx:17`, `history/history-view.tsx:17`, `status/task-list.tsx:16`, `commands/help-view.tsx:14`, `forms/settings-view.tsx:15` | `shell/view-frame` | move `ViewRow`, `ViewStack`, `ViewEmpty`, `ViewError`, `ViewHeading`, `ViewToolbar`, `ViewFooter`, `SwitchRow` to `components/view/`; `ViewFrame`, `ViewHost`, `lazyView` stay |
| `shell/view-frame.tsx:27`, `layer-row.tsx:18` | the params form's private CSS module | a shared row style |
| `shell/band-view.tsx:33-34`, `pane-label.tsx:15` | `stage/corner-stack`, `hover-label`, `stage-block` | move the three to `components/`: none needs a stage |
| `stage/stage.tsx:27` | `components/logo/theme-change` | `styles/theme` |
| `styles/measure.ts:7` | `components/segmented/fits` (`textWidth`) | move `textWidth` into `measure` |
| `styles/transitions.ts:7` | `dom/index` | import `dom/motion` |
| `commands/*` | `forms/flat-fields` | §7.3 |

### 1.3 State shared by the page

Checked for: usable alone, and twice on one page.

| What | Where | Alone or twice? | Fix |
| --- | --- | --- | --- |
| Icon names an app registers | `ui/icons.ts:35-37` | **breaks twice**: two apps with the same name and another picture, the first wins and the second draws the wrong icon | a glyph can be passed directly already (`IconGlyph`): prefer it; app names carry a prefix, and the warning becomes an error in tests |
| The style registry | `ui/styles/registry.ts:20-25` | works twice; every root gets the CSS of every module loaded on the page, another app's too | accept: layers and prefixes keep it apart |
| Tokens on `:root` | `foundations.css:34,151,293,324` | works; writes only `--msui-*` names on the host's root | accept |
| `@property` for motion | `foundations.css:14-26` | browsers ignore `@property` in a shadow root's sheet: to be checked by hand there | adopt it into the document |
| The reset | `reset.css` | limited to `.msui-root` | good |
| Fonts measured by theme root | `ui/styles/measure.ts:24,30` | **wrong in a shadow root** with no theme attribute inside: `closest` stops at its edge and the page's font is measured | step out through the shadow host |
| Escape: open layers, last used root | `ui/components/popover/dismiss.ts:66`, `ui/commands/escape.ts:89-93` | works twice: built to answer only the UI in use | keep |
| The one open route menu, the press opening a menu | `context-menu/menu-routes.ts:41`, `context-menu.tsx:299,309` | works twice: one menu at a time on a page | keep |
| Frame loop, updates, announcer | `ui/dom/frame.ts`, `watch.ts`, `announce.ts:49` | shared on purpose | keep |
| Menus with no `.msui-root` around | `shell/band-view.tsx:388,502`, `view-frame.tsx:232`, `log/log-view.tsx:272` | fall back to `document.body`, where there is no reset and maybe no theme | menus take their root from the opener once, in one place |
| Two copies of the package on a page | registry, frames, Escape are per copy | each works; Escape can be answered by both | say in the README: one copy a page |

### 1.4 App words, defaults and concepts left

There is no molecule, chain or residue in the code: such words appear only as examples in comments.

| What | Where | Verdict |
| --- | --- | --- |
| The Mol* star as the rail's default icon | `shell/rail-view.tsx:390` | the app gives its mark; the default is a neutral icon |
| The Mol* star among the library's icons | `icons.ts:24`, `icon/icon.ts:15` | Struct* registers it as its own icon |
| Wordmark, glass wordmark, splash, glass empty mark | `components/logo/*`, `components/splash`, `stage/glass-empty-mark.tsx` | **move to Struct\***, the one app that shows them (`struct/stage.tsx:21`, `views.tsx:16`) |
| Iso level control | `components/iso-level` (σ steps, `iso-level.tsx:135`) | **move to Struct\***, its one user |
| Histogram units "σ" and "absolute", σ the default | `components/histogram/histogram.tsx:52,133` | keep the histogram; units are given by the caller |
| Playback "frames" | `components/playback/playback.tsx:346` | keep: a general word |
| "Mol*'s presets", "Mol*'s Mat4" in params | comments in `components/params/*` | keep: it is core's params they follow |

## 2. Built beside the library

| | Where | What it does | What the library needs so it goes |
| --- | --- | --- | --- |
| 1 | `seqv/mount-legend.ts` (498 lines; :183, :232, :239, :270, :310) | a legend in inline styles: 11 px text, browser tips, a plain button, a browser scroll bar | `components/legend` with stepped ramps, size keys, "+n more" and a one-line form. Struct* has both legends in one window |
| 2 | `seqv/behaviors/keys-panel-dom.ts` (134; :35, :37, :71) | "Keys and gestures" dialog | the key help fed with a plain table (`InputBindingTable`, `ui/commands/keys-model.ts:37`) |
| 3 | `seqv/mount-hover-card.ts` (174; :21, :30, :88) | a floating card with rows, links, simple markdown | a floating card part |
| 4 | `seqv/mount-hidden-tracks.ts:92` | a count on a toolbar button | a count badge on `ToolbarItem`; today it is an icon |
| 5 | `seqv/header-parts-dom.ts` (211) | header buttons, own arrow keys, own Esc | `dom/focus` by itself |
| 6 | `seqv/legend-eye-dom.ts:8-10`, `header-icons.ts:8-9` | icons from the library's private `_generated` files | a public door for one icon |
| 7 | `seqv/canvas/css-tokens.ts` (183; :32, :143) | reads tokens as colours for a canvas | §7.2 |
| 8 | `struct/theme.ts:153-164` | hides the lines around the sequence band by `:has()` rules on the shell's private attributes | a seamless option of the band. Five of the rules match only a band moved into a pane; it is a shell band now (`struct/viewer.tsx:374`) |
| 9 | `struct/overlays.tsx:44-90` | own corner stack with "N more" | `corner-stack`, once a bottom corner can keep Struct*'s order |
| 10 | `struct/bands.ts` | keeps a band's size itself, because a hidden band leaves the layout | a band that hides and keeps its size |
| 11 | `struct/views/status-badge.tsx` (49) | the "Beta" pill, off the type scale and the grid | a badge for words |
| 12 | Dense app | cuts words at a word, copies text and reports it, keeps the theme, a compact press target | covered by the component and shell reports |

## 3. The same thing twice

| What | Where | Better |
| --- | --- | --- |
| CSS colour to a number | `seqv/canvas/css-tokens.ts:32`, `ui/stage/canvas-ink.ts:98`, probes in `logo/glass-mark.tsx` and `stage/stage.tsx`, the dense app | one, in `styles/` |
| Following the theme | `logo/theme-change.ts:17`, a watcher in `seqv/mount.ts:85-89` | one, in `styles/` |
| Theme list, names, light or dark, kept choice | `struct/theme.ts`, the dense app, partly `apps/struct-viewer/src/compose.ts` | one theme part; the app says only where it is kept |
| Edge and shadow of what floats | `keys-panel-dom.ts:37`, `mount-hover-card.ts:88`, the dense app | one token |
| Visually hidden text | four sheets (`skeleton:29`, `transfer-function:198`, `playback:974`, `action-footer:184`), `dom/announce.ts:182`, Seq*, Struct* | one primitive |
| Export: preview, crop, sizes | `struct/views/export/export-panel.tsx`, the dense app | one part (component report) |
| Test helpers | `ui/testing/`; apps set up axe themselves | open `testing/` |

**Tokens that do not exist.** `--msui-border`, `--msui-accent-soft` and `--msui-shadow-md` are read but never defined, in
stories of the library and Seq* and in the dense app. With a fallback the fallback always shows; without one nothing
does (`ui/components/legend/_stories/legend.stories.tsx:165`). `--msui-z-toast` is defined and never read.

## 4. Waiting needs, checked

| Need | Verdict | Note |
| --- | --- | --- |
| A view that scrolls in a band shows the library's bar and passes the wheel on at its end | **true** | the band's body is a browser scroller with `overscroll-behavior: contain` (`ui/shell/shell.module.css:465-490`) and its content is as tall as it wants, so the view's own `ScrollArea` never scrolls. Struct*'s band has three scrollers inside each other (`struct/views/sequence/band-view.ts:40`) |
| Labels on a ring keep clear of their ticks | **true**, three reports, one cause | laid as on a line (`seqc/render/ruler.ts`, `drawTicks`), then bent; an upright label is not moved out by its own box. Fix: push it along the angle by half its box |
| A header's menu says what it is about | **true**, tiny | `HeaderMenu` has no title (`seqv/header-entries.ts:233`); `openContextMenu` takes one (`context-menu.tsx:34`) |
| A selection on a derived sequence is said by name | **true**, small | the name used is its id (`seqc/render/accessibility.ts:43-50`) |
| A section made of blocks folds to its line | **true**, medium | excluded on purpose (`seqc/render/tracks.ts:116-124`); a design with three open questions waits in Seq*'s TODO |
| File readers usable outside Seq*'s runtimes | true, not UI | common library |
| Hover and selected told apart; muted text at 4.5:1 | likely | hover and pressed are 9 % and 13 % of the ink in light; contrast was not measured |
| A press target of 24 px on compact controls | **true** | the styles spec asks for 16 (§4) |
| Long words cut one way | **true** | the styles spec has both a fade and "…" |
| The page scrolls with the pointer over a sequence view | already there | `pointer.verticalWheel: 'page'` |

One definition of scrolling answers the band, the menus and Seq*'s rail. One "tokens for a drawing" answers the colours
of Seq*, the stage and any other canvas.

## 5. Where code and words disagree

| Words | Code |
| --- | --- |
| Struct*'s `_spec/scene.md:476-487`: the band is a pane | the shell's band (`struct/bands.ts:43`); the spec's next item says so too |
| `ui/components/scroll-area/scroll-area.tsx:47-52`: every scrolling area uses it | browser scrollers in the band (`shell.module.css:469`), context menu (:54), popover (:20), select (:349), command menu (`sentence.module.css:269`), markdown (:81, :182), placeholders (:21) |
| Styles `_spec` §2: cut text fades, no "…" | §5 of it uses "…" |
| DOM `_spec`, Canaries: an app keeps a copy of the axe helper | a rule that asks for copies |
| Visual language: no raw controls, no look of one's own, no accent in a view | its check (`packages/struct/viewer/_lint/visual-language.mjs`) reads Struct* only; Seq*'s DOM parts break it |

## 6. What a person sees (seen in code)

| Job | Struct* | Seq* |
| --- | --- | --- |
| Accent in the blue and high contrast themes | `#7cb9e6`, yellow `#ffd60a` | window, navigators and a rail in use stay `#5aa6f8` (`seqc/render/tokens.ts:262`, `navigator.ts:299`, `navigator-square.ts:332-368`, `rail.ts:558`): **blue marks beside a yellow UI**. A host's own accent is missed too |
| Scroll bar | 4 px, 6 under the pointer, on hover or scroll, 36 % ink | 12 px rail, always there, 55 % ink (`seqc/render/rail.ts:47,559`); browser bars in the legend and keys panel |
| Legend | square marks, eye, menu, library tips | 11 px, entries in a line, browser tips |
| Menu title | what was clicked | none |
| Text size | follows `--msui-text-*` | fixed 10, 11, 12 px on the canvas |
| Keys help | a searchable view | a small dialog of its own |

## 7. Decisions, in order of dependency

For one pull request. Deleted lines are estimates.

| # | Decision | Each app gains | Deleted | Size | Risk | Needs |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | **Layers that go one way**: `dom` → `styles` → `components` → (`forms`, `commands`, `status`, `log`, `history`) → `stage`, `shell`. The view parts, corner stack, hover label and stage block move to `components/`; `textWidth` and the theme watcher to `styles/`. A lint rule keeps it | Seq* and the dense app take a tree, list, log or key help without the shell; Struct* only changes imports | few; moves | medium | low: moves, many import lines | first; the shell, stage and component areas edit the same files |
| 2 | **Theme and tokens for a drawing**, in `styles/`: follow the theme, tokens as colours, one parser, a theme list with a kept choice, styles adopted while connected. **Seq\*'s colours then come from it**: the window is the accent, the grips and ruler the muted ink | right colours in every theme; Seq* and the dense app lose their readers, Struct* half of `theme.ts` | ~370 | medium | low; pictures of two themes change | 1 |
| 3 | **Small doors**: one icon by itself; `sideEffects` naming only the style files; commands on a plain field description, with the reader of `ParamDefinition` in `forms/`; no barrel imports from core | Seq* drops private imports and uses `@molstar/ui/dom`; a small app has commands without 360 KB of source | ~100 | medium | medium: styles register on import, so the list must be complete. Measure with `_measure/sizes.mjs` before and after | 1; the commands area |
| 4 | **No app in the library**: the marks (wordmark, glass, splash, star) and the iso level to Struct*, a neutral default for the rail, the histogram's units from the caller, icon names safe for two apps, fonts right in a shadow root | each app shows its own mark; two on a page do not mix icons | moves, little deleted | small | low: Struct* and the dense app must pass their mark | 1 |
| 5 | **One scroll look**: tokens for the bar; band, menus, select and popover on `ScrollArea`; a band passes the wheel on at its end. Seq*'s rail takes the same ink and rest width and stays visible, because it also zooms | the same bar everywhere, no trapped wheel | ~60 | medium | medium: menus and bands measure their content | 2; shell and menus areas |
| 6 | **Remove and guard**: the React bridge out (a host uses the custom element, `elements/ui-element`); `workQueue` and `latest` out; `testing/` open to the workspace; the look check covers Seq* and undefined tokens | shared test helpers; the look cannot drift unseen | ~1,300 with tests, 4 dev dependencies | small | low; Seq* needs exceptions until 8 | none |
| 7 | **Small primitives**: seamless band, a band that hides and keeps its size, visually hidden, fill column, float edge, a badge for words and for counts, a floating card | Struct* loses its `:has()` rules and size store | ~200 | medium | low | 1; shell area |
| 8 | **Seq\*'s DOM parts on the library's**: menu title, badge, keys panel, hover card, then the legend | Struct* shows one legend; Seq* gets help, tips and focus handling | ~700 | large | medium: Seq*'s bundle grows without 3 | 3, 5, 7 |

Beside these, in Seq* alone and at any time: ring labels and derived names. Folding a section of blocks should wait for
its three design questions.

## 8. Look by hand after a library change (ten minutes)

| Min | App and document | Look at |
| --- | --- | --- |
| 2 | Struct*, a small entry (1CBS): right-click a residue, a select, the command menu | menu titles, bars, spacing, Esc and focus return |
| 1 | Struct*, each theme, high contrast last, sequence band open | one accent in the band and the UI; hover and selected differ |
| 2 | Struct*, a large entry with many chains, sequence band with tracks and legend | one scroll bar, the wheel at its end, no line to the canvas; resize, hide, show |
| 1 | Struct*, Export, and a volume's inspector | crop handles, histogram, iso level |
| 1 | Struct* at about 800 and 390 px wide | rail, drawers, the toolbar's menu, nothing cut |
| 2 | Seq* Storybook: a protein with many rows, the genome ring made small, legends, hidden tracks, `?` | ring labels clear of ticks, legend, hover card, keys panel |
| 1 | The app with several canvases, its largest example | each canvas keeps its own bars and focus; nothing overlaps |

With less time: high contrast with the sequence band open, and a band that scrolls. After decisions 3 and 4 also open a
page with two viewers on it.

## Not read

- The styles `_spec` from §6 on, `.scaffolds/ui/design`, the UI's recent slice records.
- Most of Struct*'s single views and the Rondo extension's source, beyond imports and styles.
- `components/legend` in depth: what it lacks for Seq* is judged from its props.
- Contrast, real bundle sizes and pictures: not measured. §1.2 follows imports in source text.
