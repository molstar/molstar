# independent-ui: the shared UI as an independent library (2026-12-22 to 2026-12-23)

## Asked

- 2026-12-22: "things should be composable and packages/ui should be independent library": every part of `@molstar/ui` taken alone,
  no app's words in it, Struct\* and Seq\* moved onto it in the same change; core's needs first. One pull request, not pushed.
- 2026-12-22: "the spacing in the toolbar here is off: the nested buttons look weird" (the measure bar).
- 2026-12-23: "as long as the app's package size stays more or less the same or better lower, i think that's fine. removing tests only
  if we don't need them. i just want to avoid bloat."

## Decided

- What is kept, merged, moved or removed is the orchestrator's by two tests: can an app of another domain take the part alone; does it
  know an app's words, defaults or concepts. The library's rules: `.scaffolds/ui/design/independent.md`.
- Seq\* keeps its own commands and keys: the library's command layer would add 4 to 5 % to its page for fewer than 100 lines gone.
- A message takes two lines before its buttons drop their words (against icons first): an error's Retry is read.
- No package dependency cycle, but those `release-rules.mjs` names with why: graphics' WebGPU tests in the headless engine.
- Not taken: a step for one large file in core's reader (measured, no gain); the shell's heads on `ItemLine` (no less code).

## Delivered

| Stage | What | Verified by |
|---|---|---|
| 0 | pictures and measures of the base, a red test a bug | 89 pictures, two runs equal |
| 1 | ids past 2^53 exact, assemblies without targets, one way of imports, core's small modules | merge checks; conformance over each codec |
| 2, 3 | form rows and one drag, themes and tokens, plain command fields, the pointer at rest, keys and Escape | merge checks, pictures, both apps by hand |
| 4 | one action, one floating part and card, cut text, search, the shell with parts and holds, item lines, canvas tools, picture and video export, React | the same; `examples/ui-react` in CI |
| 5 | Seq\*'s panels on the library, its command layer measured | the same |
| end | a newcomer's four pages from the docs alone, what stopped them put right; Struct\*'s start as light as before | sizes, the close checks, 89 pictures, both apps by hand |

## Cost

About 60 agent-hours of building and fixes, 1.6 of reviews, 0.2 of the newcomer's try, over 30 lanes. Against `51e60324c` with
`c2149e220`: +73,800 and −35,100 lines, more than half of the growth tests.

## Learned

See the fold-back in the work folder: what a check says is read before it is told; sizes are compared from the first merge on; a
newcomer's try belongs before the last stage.

## Left open

- `packages/struct/TODO.md`: Reset layout and the strip, `camera.frame` without a canvas, cancel in a lazy load, actions that are no
  commands, a keyword asked again.
- Graphics': an inset for what the canvas draws at its bottom edge; about 60 WebGPU tests that fail on this Mac on the base too.
- Not tried: a real touch screen or pen, the browser's own 200 % zoom, React 19, an input method editor, a screen reader.
