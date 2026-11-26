# Fixes: slice-1's small findings

## Open

Found by the novice pass (2026-11-26), reproduced by the orchestrator in the pane; carried to slice-2 (its SNAPSHOTS
and SHELL lanes):

- **Settle times out while the page draws no frames** (every MolViewSpec story in a hidden pane: "Not settled after
  30000 ms: frame: a frame asked for", 13 times; reproduced). A hidden page pauses animation frames, so a frame asked for
  never comes. Kind: bug or a design question (plugin-context.md, Settle: does a paused clock hold settle?). Done when:
  the rule is in the design, and a hidden page either settles without the frame or reports a paused clock once.
- **MolViewSpec stories at phone width** show the structure as a sliver (the text panel takes ~95 %). Kind: look (the
  Storybook's stage, ADAPTER's `RealStage`). Done when: the stage stacks the panel under the canvas below 600 px.

- **Red at the base** (SCRUB, 2026-11-26): `pnpm check:workspace` stops on `@molstar/plugin-ui`'s `./*.css` export with no built `lib/*.css` in a fresh worktree (a build-order or check question). Kind: check. Owner: slice-2's first FIX. Done when: green in a fresh worktree. (The `tsc -b` half, `legend.tsx` TS7053, was stale incremental build info: `tsc -b packages/ui --force` is clean; slice-2's orchestrator, 2026-11-26.)

## Fixed

MDLINKS (`da6adb288`): the novice's button links.

- **MolViewSpec's button links show as text** (`Struct*/Viewer/MolViewSpec stories/Animation`: "[[⏵ Play Snapshots]]
  (!play-snapshots)" is a plain element, not a link; reproduced: the accessibility tree has a `generic`, no link). The
  steps panel renders `[text](!cmd)` (FIX-B) but not MolViewSpec's `[[text]](!cmd)` buttons. Kind: bug (markdown).
  Done when: the button form renders as a button that runs the command through `readLink`, with a test.

Stage B's fix point (FIX-B, `45c3f44b3`):

- **The command menu's model loops forever** (MOCKS1, 2026-11-26, `packages/struct/plugin` menu, CMD's). The default
  spec, `createStructMenu(plugin, {})`, then `plugin.commands.want()` (what `CommandMenu` does): `plugin.commands.commands`
  changes in a microtask loop, timers starve and the page freezes. Likely: `MenuGroups` calls
  `commands.listen(() => lazy.stale())` and the lazy make republishes the list. Kind: bug (blocks the Commands mock).
  Done when: a headless test that the list settles after `want()` (one publish), and the Commands mock on the real
  plugin.
- **Hover's "core's lines" test bounded by wall-clock** (EXTHOST's runs, twice, 2026-11-26, `packages/struct/plugin`
  `features/hover/_test/hover.test.ts`): its label budget is a real clock; it fails under load, passes alone. Kind: bug
  (a quick test with a clock: the root AGENTS.md's rule). Done when: the budget read from the clock port, the test on a
  manual clock; the wall-clock bound, if kept, in `itWithin` (heavy).
- **Tests that depend on order outside Struct\*'s plugin** (SEQ's shuffled run, seed 1795650943023, 2026-11-26):
  `packages/struct/storybook` `real-plugin.test.ts` (its tests share one plugin: a run count depends on order;
  reproduces in its folder); `seq/viewer` `header-race.test.ts` and `sequences` `tiles/server.test.ts` (pass alone).
  Kind: bug (isolation). Done when: green under that seed and three more.
- **Seq\* tests fail by order** (SEQ and its review, 2026-11-26, `packages/seq`). Shuffle seed 1795648876950 fails
  `names.test.ts` "delayed source" and `structure-link-stories.test.ts` "Color by this track", with Seq\*'s files alone;
  another shuffled run fails 3 tests in `packages/seq/core/src/structure/_test/colors.test.ts`. Red at SEQ's base (B5).
  Kind: bug (a test's isolation). Done when: green under those seeds and three more.
- **A MolViewSpec story's steps change the markdown, not the scene** (the orchestrator's look at ADAPTER's merge,
  2026-11-25, `Struct*/Viewer/MolViewSpec stories/Kinase`). Next goes 1/11 → 2/11 and the step's markdown shows, but
  the 3D view is step 1's (its "ABL Kinase" label still drawn): `snapshot.next` on a `data.load-mvs` load does not
  apply the step's state (SESS's snapshots, DATA's loader), or applies it without a redraw. Kind: bug. Done when: a
  headless test that a step's state replaces the previous one (the label gone on step 2), and Kinase stepped in the
  pane shows each step's scene.
- **The built plugin and the design disagree on the session's place** (MOCK-B, 2026-11-25, `packages/struct/plugin`
  against composition.md, session.md). Built: `Session` is its own feature (the mock: `Core` holds it, no `Session`
  export); `StructFeature.session.transformers` (the design: top-level `transformers`); `models.session` is
  `{placeholders, lastOpen}` (the mock: `SessionSummaryModel`); `config.session.form` without `'ask'`, `encoding` with
  `'auto'`, `fullRatio` and `snapshot.restoreMs` added (the design: restore time is `viewerSpec.restoreMs`). Kind:
  missing design or a drift: each either the design amended (a small amendment, its line) or the code moved. Done
  when: the design and the code say one thing, the mocks with them.
- **`selection.set-granularity`'s gestures** (MOCK-B, 2026-11-25): built `'select'` only, the mock five. Kind: drift.
  Done when: one of them follows the other with a design line.

- **hover-label's scroll test fails by order** (GROUP's shuffled runs, 2026-11-25, `packages/ui`). `stage/_test/hover-label.test.tsx`
  "is invalidated by a scroll…" fails alone with `--sequence.shuffle --sequence.seed=1795628756335`; red at GROUP's
  base (`c13c7f48c`). A bug in the test's isolation (kind: bug). Done when: green under that seed and three more.
- **chord display follows a global platform** (GROUP's shuffled runs, 2026-11-25, `packages/ui`).
  `commands/_test/items.test.ts` "chord display > follows the platform the host set" depends on the order of the global
  `KeyPlatform.mac`; fails alone with seed 1795628789587; red at the base. The file restores the global it sets (root
  `AGENTS.md`, Tests). Done when: green under that seed and three more.
- **serial-map-cache fails shuffled** (ENGINE's shuffled run, 2026-11-25, `packages/graphics`).
  `packages/graphics/src/theme/_test/serial-map-cache.test.ts` fails under `--sequence.shuffle` on its own file, red at
  the base (graphics untouched by the lane): an order dependence between its tests. Done when: green under four seeds.
- **A tooltip shown follows the pointer to the next item** (the author, 2026-11-25, every surface with tips: "once a
  tooltip is shown and user moves to the next item, it should show immediately ... not "disappear and wait again"").
  The author then: "should prolly have "tooltip groups" for this so it applies selectively". `@molstar/ui`'s
  `installTooltips` (`components/tooltip/tooltip.ts`, `show`) waits `ShowDelayMs` for every new anchor. A **tooltip
  group** is the nearest ancestor with `data-tip-group`, else an implicit one: `role="toolbar"`, `menu`, `menubar`,
  `listbox`, `tree`, `tablist`, `grid`, a list's rows. While a tip is shown, or within a short grace after it hides
  (about 300 ms, a constant beside `ShowDelayMs`), the next anchor **in the same group** shows at once; another
  group's, or one with none, waits (kind: look). `data-tip-group="none"` opts a container out. The rule:
  ux-principles.md, section 6; ui's tooltip `_spec`. Done when: tests with fake timers, "a tip moves to the next item
  of its group at once", "a tip in another group waits", "after the grace the group's first tip waits again", "an
  implicit group (a toolbar's role) hands off", "focus from the keyboard keeps its own rule"; the tooltip stories
  (a toolbar, a tree, a toolbar beside a list) checked in a visible pane.
- **plugin.api's count depends on order** (SECSTORE's shuffled run, 2026-11-25, `packages/struct/plugin`).
  `src/_test/api.test.ts` expects `count: 1`, which holds only in file order; fails with `--sequence.shuffle
  --sequence.seed=1795632797636` (CORE's test, untouched by the lane). Done when: green under that seed and three more.
- **compute-properties reads through the run's scope, untested** (SECSTORE's merge, 2026-11-25). `structure.compute-properties`
  now passes the run's `ctx.assets` to `properties.ensure`; no test pins it. Done when: a test where a `link` run's
  fetching provider is refused a private host, and a `person` run's is not.
- **A check refusal names its field** (SECSTORE, 2026-11-25). `CommandRefusal` has no `field`, so `storage.clear`
  without `confirm` is `invalid` without `field: 'confirm'`. Add `field?` to `CommandRefusal` (ui), carried to the
  outcome's `field`; `storage.clear` and `storage.forget` use it. Done when: a ui test and the storage test name it.
- **The virtual list's entering fade eases in and out** (the orchestrator's easing check, 2026-11-25, `@molstar/ui`).
  `components/virtual-list/virtual-list.module.css:65`: `.enter` uses `--msui-motion-base var(--msui-ease-in-out)`; an
  entering fade takes `--msui-enter` (styles, Motion 7.1). Done when: the token used; the styles check green.
- **The wordmark's motion off the tokens** (the same check). `components/logo/wordmark.module.css`: raw `ease-in-out`,
  `ease-out` and hard-coded durations; use the motion tokens where one fits, and say in a comment which long,
  decorative durations stay literal. Done when: the styles check green; the logo story unchanged by eye.

**Fixed** (FIX, `f9ca7f69e`; the orchestrator, `45e03868e`: the region axe flake's cause, five test files leaving a
`[popover]` display style in the shared document, now `testing/popovers.ts`'s `showPopovers()`).

