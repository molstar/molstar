# UI: an independent library, its parts usable alone

# Description

`@molstar/ui` becomes a library whose parts can each be taken alone, by a page of any domain, with no app's words in it. Struct\* and
Seq\* run on it. The rules: `.scaffolds/ui/design/independent.md`; each area's `_spec/`.

## Library (`@molstar/ui`)

- Start: `mountUi` puts content with styles, a theme and tips in an element of a page; `UiPart` shows any part in a React page
  (`examples/ui-react`).
- Imports go one way, and one part no longer brings the rest: no icon set with a button, commands described by plain fields.
- Shell: `ShellOptions.parts` loads only what an app takes; `ShellModel.hold` changes the layout for a while and gives it back;
  `ShellModel.onChange` says who changed it; a view reopens where it was.
- Stage: `ItemLine`, `stageTools` (tools that draw on the canvas), `CornerStack`, `FloatingCard`.
- Commands: one `Action` for everything that runs; `catalogue()` lists every command as data; `rootKeys` for an app's keys and Escape.
- Fields: one edit for all a drag changes: one undo step, taken back by Escape.
- Text and scrolling: one rule for cut text (`CutText`, `CutLine`, `CutMiddle`), one scroll bar (`ScrollArea`).
- Pictures and themes: sizes, print and crop (`picture/`), tokens read for a canvas (`styles/drawing`).

## Core, model, extensions

- Integer ids past 2^53 stay exact in `@molstar/core/repr`, with a `uint64` column; Seq\* compares, filters and shows them by their
  digits.
- Particle lists of an assembly read without their targets skip the targets' sites.
- `@molstar/video-export-extension/frames` encodes an app's own frames, no viewer needed.
- `version:check` refuses dependency cycles, but those `release-rules.mjs` names with a reason.

## What shows in the apps

- Struct\*: names end in "…"; Escape gives a drag back; a chosen background color is kept; an error's message wraps beside its buttons;
  the measure bar is one even row; the axes and the scale line stand clear of the selection bar.
- Seq\*: the shared keys panel and card; a ring's legend is always there; the canvas follows the blue and high contrast themes.

All of it: `.changelogs/unreleased/independent-ui.md`.

## Breaking

- `parseCryoEtDataPortalNdjson` returns an error for a line that is not JSON, where it threw.

## Sizes (gzipped)

- Struct\*'s start (the app: the default composition with its extensions): 1,887 kB before and after. The whole app: 6,705 → 6,815 kB (+1.6 %), for layout holds, edits taken back, floating
  parts, stage tools, changeable keys, theme changes and cut text. Measured before #2121 was merged in.
- The plugin without UI, on today's `origin/master` and here: minimal 1,370 → 1,376 kB, default 1,560 → 1,540 kB.
- One part alone: commands 68 → 28 kB, the command menu 129 → 64, the tree 51 → 37, the shell 86 → 69. Larger: the context menu 27 → 34,
  the legend 29 → 35, the stage 41 → 49.

## Known

- `features/canvas/helper-raise.ts` raises the axes and the scale line by wrapping the canvas's props, until graphics takes such an
  inset.
- On a Mac's WebGPU (Dawn on Metal) about 60 of 812 tests fail, on `origin/master` too: surfaces made on the GPU, particle targets'
  levels. No graphics code changes here; the WebGPU job is the word on them. One, "keep a chain drawn in every frame while its finer
  levels are let go", failed once in five runs here and in none of five there.
- The nightly bound of a built-in keyword asked again on a million atoms (0.5 ms) fails, on `origin/master` too: 16 ms.
- Not tried: a real touch screen or pen, a screen reader, an input method editor, React 19.

Stories to look at: Foundations/In a page; Components/Command menu, Context menu, Cut text, Crop, ItemLine, Scroll area; the shell's and
the stage's; `examples/ui-react`.

## Actions

- [x] Added an entry file to `.changelogs/unreleased/` (see `.changelogs/AGENTS.md`)
- [x] Updated headers of modified files
- [x] Added my name to `package.json`'s `contributors`
- [x] (Optional but encouraged) Improved documentation in `docs`: the packages' specs and READMEs

🤖 Generated with [Claude Code](https://claude.com/claude-code)
