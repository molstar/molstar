# Lane LINE: the toolbar line by item priority, the activity, tool groups, the subject, a middle cut

**Model**: strong. Branch `ui7/line`. Beside you: STAGE (`shell/` placements, `stage/stage.tsx`), STRIPS (`shell/`
bands, registry), COUNT (`@molstar/core`'s `util/number.ts`); you never edit their files.

**Why**: shell design D3, its bullets from "Items yield by priority" to "Compact keeps four": a dense app keeps one
line over its content at every width without laying it out itself.

**Read first**: `.scaffolds/ui/design/shell.md` D3; `packages/ui/src/stage/_spec/README.md` § 3.2;
`status/_spec/README.md` § 2; `styles/_spec/README.md` § 10 (cut text); the code: `stage/toolbar-line.tsx`,
`stage/toolbar-line-model.ts` (`lineFit`), `status/selection-bar.tsx` and its css, `components/toolbar/toolbar.tsx`
(groups, `grouping: 'separators'`), `components/segmented/fits.ts`.

**You own**: `stage/toolbar-line*`, `status/selection-bar*`, `status/selection-summary.tsx` (new),
`components/cut-text/` (new), `styles/measure.ts` (new), their tests and stories; stage spec § 3.2, status spec § 2,
styles spec § 10's middle-cut lead.

**Items**, a commit each (pinning test first):

1. **The line without priorities pinned**: a test that records `lineFit`'s `shown` and `fit` for a line of tools,
   options and view at 13 widths (360 to 1600) on the parent, kept green through every item.
2. **Items yield by priority** (`lineFit` over items: `priority`, `forms` `full | icon | menu`; the defaults fields 10,
   view 20, subject 25, tools 30, activity 40; ties to the later item; the chip never yields): a seeded property test
   (no width at which a higher-priority item has yielded more steps than a lower one); measures kept per form, read
   once per layout write or resize; `toolbar-line.quick.ts`-style allocation case if a quick perf case fits the
   package's `test:perf` (0 B a resize warm), else say why.
3. **Tool groups** (`tools` takes `{ id, label, tools }[]` as well as the flat list): separators; folded to one menu,
   the groups are its sections.
4. **The activity** (`ToolbarLine.activity?: LineActivity`: `when`, its items, `narrow` items, priority 40): after the
   tools while held, its width from the subject; a test that the tools' and view's edges stay as it comes and goes.
5. **`SelectionSummary`** (`status/selection-summary.tsx`): the selection bar's content with no surface of its own,
   its buttons at `--msui-button-height`; `SelectionBar` draws it in its frame, its tests unchanged.
   **The subject** (`ToolbarLine.subject?: LineSubject`, `minWidth` 120): stretches, its fit as the bar's, its `icon`
   form a count badge on one button whose menu is the actions.
6. **`CutText` and `measureText`**: `cut: 'end' | 'middle'`, `keep` characters of head, 2 px slack, the whole in the
   tip (`data-tip-overflow`); `measureText(text, token)` a canvas 2D context, a cache of at most 2,000 entries, a
   per-token average advance headless; tests: head, tail and count at three widths, headless; the cache bound.
7. **Compact keeps four** (`keep: 'compact'`): the activity narrow, the active tool, the subject's icon form with its ⋯;
   the rest in the view's one menu; with neither activity nor subject, as built (pinned).
8. **Line contributions that come and go**: the line's items and tool groups, and the View menu's rows, take a
   registration that returns its undo (`line.register(...)` or a reactive list as `tools`, `view`: pick one shape for
   every point, say which); a module that registers nothing draws nothing; its undo takes them away (a test each).
   The shell's points (views, bands, rail items) are STRIPS': use the same shape (name it in your spec lead so STRIPS
   can follow; the orchestrator relays it). Shell design D7 "Contributions that come and go".
9. **Spec and stories**: stage spec § 3.2 bold lead "Items yield by priority" (L1–L4, L6 rules), status spec § 2 bold
   lead "SelectionSummary", styles spec § 10 bold lead "A middle cut"; a story `Stage/Toolbar line/By priority` (a
   width control 360–1600, two tool groups, an activity toggled, a subject over 1 to 40,000 items with three actions,
   a view of five items) and `Components/Cut text/Middle`.

**Budget**: the stage view at most +6 kB (214.8 kB at the slice's start, bound 225); the status and cut parts are in
it.

**Composition sites**: `ToolbarLine` is composed by the package's stories and its size measure only (search to
confirm); `SelectionBar` by Struct\*'s viewer: its behaviour and tests unchanged.
