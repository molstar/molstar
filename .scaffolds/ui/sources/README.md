# Sources

What the `@molstar/ui` work is drawn from (§sources). Each source says what it is, what we take, what we leave and
why. Sources point at the designs, never the other way (§self-contained); the designs restate every idea taken as the
package's own need, in its own words (manifest, §own-terms). The drafts named here are in the open work folder
(`foundations`); agreed, each is a design in [design/](../design/README.md).

## The table

| Source | What it is | What we take | What we leave, and why |
|---|---|---|---|
| **A mesoscale viewer's composed app** (read as input, never cited) | an app composed on the shared shell, with its own shell layer playing each behaviour the shell lacked, and a list of what it needed from a shared shell, read again from the composed app | the mechanisms, restated in [Needs](#needs-restated): the canvas under the shell with a free rectangle; folding in place, with a fold the person made kept apart from one the part made itself; one toolbar line in three segments with their overflow rules; views placed on the stage (replace, beside, over, off) with refusals and reasons; a bottom region with a tab header; named chrome slots that yield by cutting; views registered after mount at their homes; one context menu by the kind of the thing under the pointer, with a title row that widens and narrows; multi-select by one grammar in every list; keys scoped by a context the app names; cut text whole on hover; a legend whose entries act; timeline rows; a grouped list; a selection bar with its count; a find box with grouped answers; linked panes; a kept-alive part; an ordered Escape ladder; sections that say how many rows they draw | its app layer: its domain words and their table, its modes and their names, its tools, its hierarchy levels and their thresholds, its part names, keys and orders, its menus' rows, its views (graphs, plots, slices), its composition contract and merge, its Escape ladder's rungs, its wording rules. Why: they are one app's meaning; `@molstar/ui` gives the mechanism and the app fills it (manifest, §app-invariant) |
| **Struct\*'s viewer** (`packages/struct/viewer/src`) and its scaffold's UI designs (`.scaffolds/struct/design/`: [views](../../struct/design/views.md), [ux-principles](../../struct/design/ux-principles.md), [interaction](../../struct/design/interaction.md), [packages](../../struct/design/packages.md), [visual-language](../../struct/design/visual-language.md)) | the first app on the shell: a docked panel column, on-demand panes docked or popped out, a stage with corner overlays, a toolbar pill, bands over the canvas, its own keys and focus plumbing | what is generic in it, moved into the package with generic names (the shell draft, Reconciled): the layout keeper (debounced `save` through a store port, per-view floating places, the free-corner placement under a top inset); conditional views falling back to the view shown before; the open list of on-demand panes and its busy guard; the ordered list with a rest marker and the patch-or-remove overrides; the lazy renderer with its failure line; corner overlays capped with "N more"; the toolbar's overflow group that follows its items and items bound to a pane; the hover relay from outside the stage; a band's kept height; the chord parser (`chordOfId`) and the text-field chord rule; its gestures as the grammar every list follows (Shift extends from the last pick, Mod toggles) | its plugin, its commands and codes, its places model, its parts' names (the atom menu, the story bar, the frames bar), its defaults (420 × 480 boxes, two overlays a corner, the 560 px pill fold), its words ("View options", "Plot"). Why: one app's choices, which stay its defaults over the generic part |
| **`@molstar/ui` as it stands** (`packages/ui/core/src/*/_spec/`: shell, stage, commands, styles, dom, status, the components' specs) | a mature shell (one docking model, the main area's region, ports to the app, layers, compact), a stage with chrome slots and ink, a command layer with scopes and a keymap, the components | everything it has: the redesign extends its model and its ports, never a second engine. Its foundational choice "docked is beside the main area" is questioned (the shell draft, Decision 1) | its own app words in its specs (examples naming one app's panels, presets and services), to be rewritten generically (the components draft, C14). Why: a spec of a shared package read by every app |
| **Docking libraries** (dockview, Golden Layout, FlexLayout, Lumino's DockPanel, Qt's Advanced Docking System) and the layouts of VS Code and Blender | open docking layouts: groups in split trees, drop overlays, edges that fold, floating groups, layouts as one value changed by actions | their behaviours, as precedents in the docking draft: five-zone drop overlays and a landing preview, edge containers that fold to their tab strip, a group moved as one, locks per node, one serialized value | their code and models (each its own rendering and framework, around which the shell's kept bodies, region and ports would be rebuilt); pop-out browser windows (a canvas cannot move between documents). Why: the shell keeps one model and takes their gestures |
| **Seq\*'s use of `@molstar/ui`** (`packages/seq/viewer`) | the DOM runtime, commands and keys, buttons, the toolbar, the context menu, tooltips, `Segmented`, history; not the shell or the stage | a second consumer of the keys (`formatChord`, the command types), the toolbar and the context menu, so a change there is checked against it; its sequence surface is one more place the selection grammar holds | its own shell-less layout. Why: it composes the components, not the shell |

## Needs restated

Each need as `@molstar/ui`'s own, with where it stands on `master` (**there**, **partly**, **missing**, or **app
layer**: not the package's) and the draft that answers it.

### The shell

| # | Need | Stands | Draft |
|---|---|---|---|
| N1 | The main area full-size under the docked parts, the rectangle they leave free a state an app reads (to centre its content), the focus to the main area on a press, the main area's colour under the parts | missing (docked beside the main area, shell › 1) | the shell draft D1 |
| N2 | Folding as a state of a docked group, to its edge or its header; a fold the person made kept apart from one a part made for having nothing to show; `reveal` for an action that needs a part; removing only from a menu, with a way back | partly (`collapsed`, ✕ folds, `hidden`, `onDemand`) | shell D2 |
| N3 | One toolbar line over the main area: a tool segment, an options segment and a view segment, a state-driven chip; overflow by rule (options yield first, the view segment to one menu, the whole line to one menu when compact) | partly (`StageToolbar` in the corner, `ToolChip`) | shell D3 |
| N4 | Views placed on the stage: replace, beside (by side), over, off; refusals with reasons; at most one over, Escape removes it; motion between placements; linked panes | partly (the main area's region: split, top, maximize, grid) | shell D4 |
| N5 | A bottom region and a left region as homes, folding to a tab header or an edge, tab titles with counts | missing (homes made right of the main area) | shell D5 |
| N6 | Named chrome slots, one line each, yielding by cutting; offsets by what is placed; corner stacks capped with "N more" | partly (`Stage`'s slots) | shell D6 |
| N7 | Views registered after mount land at their home by order, the group's open view and fold kept | partly (a missing home is made at the right) | shell D7 |
| N8 | Sections that say how many rows they draw, the view's one empty line when none does | missing | shell D8 |
| N9 | The layout kept through a store port, debounced; conditional views falling back to the one shown before; lazy views with a failure line; ordered contributions with overrides | missing in the package (an app's own) | shell D9 |

| N31 | Drag a view (or a group) onto a target: another group's tabs, a group's edge, the shell's edge, beside or over the content, out to a window; the same by keyboard; locks the app sets; undo of a move | missing (the layout menu only; shell › 2.1, "not yet") | the docking draft L1–L5 |

### Menus and selection

| # | Need | Stands | Draft |
|---|---|---|---|
| N10 | One context menu by the kind of the thing acted on, routes declared by the app, rows as commands with reasons, at most nine and More…, a title row stepping wider and narrower, the menu of the selection when the thing is in it; opened by right-click, the menu key, Shift+F10, a press held | partly (`openContextMenu`, `commandItem` with reasons) | the menus-and-selection draft M1 |
| N11 | Multi-select in every list by one grammar (click, Shift range, Mod toggle, Mod+A, Escape), bound to a selection the app owns; a hovered row the app can set | missing (`Tree.selected` is one key) | menus-and-selection M2 |
| N12 | A selection bar with its count, the selection's kinds, and its actions | partly (`StatusChip`: label, click, ✕) | menus-and-selection M3 |
| N13 | A find mode in the command menu: an input box with the query, answers grouped by source | missing (rows only) | menus-and-selection M4 |
| N14 | A hierarchical pick (a path, a level, widen and narrow) and a breadcrumb over it | missing | menus-and-selection M5 |

### Keys

| # | Need | Stands | Draft |
|---|---|---|---|
| N15 | Keys scoped by a context the app names (a mode in effect), not only by a DOM element; one chord resolved by the contexts in effect; a binding that cannot run yields; Help lists a chord once with each context's command | partly (element scopes, `data-msui-scope`) | the keys draft K1 |
| N16 | One Escape ladder: layers the app declares, innermost first, one per press | partly (overlays' `dismissable`) | keys K2 |
| N17 | The chord parser and the text-field chord rule public | partly (private in the keymap) | keys K3 |

### Components

| # | Need | Stands | Draft |
|---|---|---|---|
| N18 | Cut text whole on hover in every row, the toolbar's words, a legend's title | partly (`data-tip-overflow` in captions, expandables, the legend's title) | the components draft C1 |
| N19 | A legend whose entries act (show and hide, select, a menu), a header slot stating its question, hatched and outline glyphs, a width floor | partly (swatches, ramps, fold) | components C2 |
| N20 | Timeline rows: names whole on hover, the rate select unclipped, positions formatted, an empty state with no clock | partly | components C3 |
| N21 | A grouped list: folding groups, rows that open in place, the selection grammar | missing | components C4 |
| N22 | A tree row's focus within a frame | partly (about 29 ms) | components C5 |
| N23 | A params form's typed field named by its row's label | missing | components C6 |
| N24 | `Button` passing `data-*` | missing | components C7 |
| N25 | A labelled `Segmented` in a narrow container | partly (stacks vertically) | components C8 |
| N26 | jsdom's "Could not parse CSS stylesheet" warning | not reproduced in the package's own lane | components C9 |
| N27 | A kept-alive part: built once, shown and hidden, paused while hidden | partly (`activity`) | components C10 |
| N28 | A cascading eye over a tree's rows | missing | components C11 |
| N29 | A breadcrumb, a small meter, a toolbar holding a caption and a badge, a card's text size | missing | components C12 |
| N30 | The rail's mark for a view that changed while another was open | missing | components C13 |

### App layer (not the package's)

The modes, their names and their entry and exit; a composition contract and its merge; a level ladder's levels and
thresholds; a menu's rows; a toolbar's tools; a strip's order; Escape's rungs; the words for one domain.

### Rows, commands and the stage's line

Line numbers are `master` at `81016e152`.

| # | Need | Evidence | Stands | Work |
|---|---|---|---|---|
| N32 | **A command kept out of the command menu** by its definition, its key and its callers as they are. | `commands/manager.ts:227`, `:305`: `children` and `query` give every command; `CommandDefinition` (`commands/types.ts`) has no such field | missing | `slice-9` |
| N33 | **A command that runs again while its key is held**, by its definition. | `commands/manager.ts:663`: a repeated keydown is dropped | missing | `slice-9` |
| N34 | **A number field with no value shows its default** as a placeholder. | `components/params/number-field.tsx`: no `placeholder` | missing | `slice-9` |
| N35 | **The params form's generated rows on `Row`'s label column and baseline**, a note under its value. | `components/params/extra-controls.module.css`, `params-form.module.css`; to be measured in the browser tier | partly | `slice-9` |
| N36 | **A select opens given groups, and its list may open beside its field.** | `components/select/select.tsx:52`, `:228`: the current option's group alone starts open; over the field or inline, where `Floating` has `below` | partly | `slice-9` |
| N37 | **A tree keeps its scroll where the focus comes back** from a menu or a popup. | `components/tree/tree.tsx:254–272` (`enter`): the focus goes to the selected row, which scrolls to it | missing | `slice-9` |
| N38 | **A status message cut on the line is whole on hover.** | `status/status-line.tsx:115`: the pill's tip is "Show log" | partly | `slice-9` |
| N39 | **The stage's bottom row keeps a share for its status and the width of its corner.** | `stage/stage.module.css:218`: three columns, `reserve` for the middle alone | partly | `slice-9` |
| N40 | **A card at the stage's top left, under the toolbar line.** | `stage/stage.tsx`: `topRight` and the corners' stacks; no top left slot | missing | the stage's work |
| N41 | **The toolbar hidden after a time without input**, back on any. | `stage/stage.tsx:110` (`toolbarShown`): the app's to set, no idle rule | partly | the stage's work |
| N42 | **The toolbar line: a menu inside a tool group, a subject with nothing selected.** | `components/item-line/line-types.ts`, `stage/line-items.tsx`: any item, tools and subject among them; a priority an item stands | partly | the stage's work |
| N43 | **Several stages in the main area as a grid**, a label each. | `shell/_spec/README.md`, section 2.1: the region splits and grids panes; whether that is enough is read first | partly | the stage's work |
| N44 | **A tool that claims drags and clicks, with modes, as a shared contract.** | `packages/struct/plugin/src/features/tools/tool.ts`: one app's, by clicks | missing | the stage's work |
| N45 | **`reorder` along a horizontal axis.** | `components/reorder/drag-to-reorder.ts`: rows, one under another | missing | the stage's work |
| N46 | **A status message that says how long it stays**, for one whose actions are an offer to read and answer (about 20 s). | `status/status-model.ts:72` (`messageMs`): `fadeMs`, twice it when `costly`, at most three times; `post` takes no time | missing | `slice-9` |
| N47 | **What an emptied number field does, by its context**: its old value back, or no value and what that means to the caller. | `components/params/number-field.tsx`: the old value back, always | partly | `slice-9` |

### Shell parts, tips and rows of a canvas app

Line numbers are `master` at `e6918d9ee` (N59, N60: `e420b11ea`).

| # | Need | Evidence | Stands | Work |
|---|---|---|---|---|
| N48 | **A rail press that folds its column no longer reads as open** under the pointer. | `shell/shell.module.css:853`: hover step 3, selected step 4 | missing | `slice-10` |
| N49 | **The shell's tips reach its menus**, opened at the closest `.msui-root` outside it. | `shell/shell-view.tsx:196`: `installTooltips(root)` | missing | `slice-10` |
| N50 | **A title's tip wraps**, never cut. | `components/tooltip/tooltip.module.css:22`: one line, an ellipsis | missing | `slice-10` |
| N51 | **A greyed menu row's reason beside the menu**, whole. | `components/context-menu/menu-level.tsx:447`: `data-tip` below | missing | `slice-10` |
| N52 | **`Row` with an end slot** after its value. | `components/params/extra-controls.tsx:53` | missing | `slice-10` |
| N53 | **A status message's actions yield** before its words. | `status/status-line.module.css:151`: `flex: none` | missing | `slice-10` |
| N54 | **A timeline row's controls laid from their start** on a host's columns. | `components/playback/playback.module.css:506`: `1fr auto 1fr` | missing | `slice-10` |
| N55 | **An over view of a size**, the content outside it neither dimmed nor covered. | `shell/region-view.tsx:155`; `shell.module.css` `.overView` | missing | `slice-10` |
| N56 | **A `show` picks the compact sheet's view** whatever the layout. | `shell/compact-view.tsx:56`: picks on the open docked views' change | missing | `slice-10` |
| N57 | **A rested group's view leaves the compact sheet.** | `shell/compact-view.tsx:63`: `shown` reads no fold | missing | `slice-10` |
| N58 | **A side column's head that rests alone**, its lower groups open. | `shell/folds.ts:86`: the head's fold is the column's | missing | moved out of `slice-10` (a design first); `slice-11` |
| N59 | **A tool's drag hands on every sample**, with its time: the coalesced ones and the slop's. | `stage/stage-tools.ts:32`: `StagePointer`, one point a move | missing | `slice-11` |
| N60 | **A pane beside the content as tall as its content**, the rest of its side the content's. | `shell/region-sizing.ts`: a node sized along its split only | missing | `slice-11` (a design first) |

### An action at work, an inspector's and a row's parts

From the audit of an app that composes the package (2026-12-24); evidence and lanes in `slice-12`'s plan.

| # | Need | Stands | Work |
|---|---|---|---|
| N61 | Whether a command is running, for given values. | missing | `slice-12` |
| N62 | An action that says it is working. | missing | `slice-12` |
| N63 | One timing for waiting. | partly | `slice-12` |
| N64 | A button of words alone that shows it is working. | missing | `slice-12` |
| N65 | A form's button keeps the focus while it works. | wrong | `slice-12` |
| N66 | One content state, for a row's line and a view's body. | partly | `slice-12` |
| N67 | A lazy part that failed can be tried again. | partly | `slice-12` |
| N68 | A bar of a few actions, the rest in "…". | missing | `slice-12` |
| N69 | A color tile that opens its picker where it stands. | missing | `slice-12` |
| N70 | The keyboard stays the app's when the focused element is removed. | wrong | `slice-12` |
| N71 | A scale bar of the page's own, placed anywhere. | missing | `slice-12` |
| N72 | Actions look like actions at rest, everywhere; what cannot be pressed never does. | partial: a rule for a block's toolbar only | `slice-12` |
