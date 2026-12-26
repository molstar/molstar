# The stories viewer: the app read and run

Read: design.md, `apps/stories-viewer/src`, `@molstar/struct-plugin/story`, `canvas.set-shown-look`, the mended
`snapshots/model.ts`, `picture.ts` and `drawing-weight.ts`, the change to `scripts/deploy.js`. Run: production builds of
21:27 of both apps in a scratch folder, in headless Chrome with a software GPU, every request answered by the test. No
deploy was run.

## Findings

1. **Medium: illumination does not wait while a step moves.** With the reader's Illumination on and a step's 4 s
   transition playing, `illuminationWaits` is false throughout (read in Struct\*); the page's View says "Refining 3%" all the while, not
   "Waits while this step moves". `wait` listens to the engine's `isAnimating`; the story's transition plays on the
   model's own clock (`transitionPlaying`) and never sets it. The unit test sets `isAnimating` by hand, so it passes. A
   scene that spins does wait. Cure: `models.snapshots.transitionPlaying` too, and a test that plays a step.
2. **Medium: a video goes on when its panel is closed, and takes the reader back.** Save the video, Escape, → : step 2
   shows; some seconds later the page is at step 1 again (address `#k0`) and `story.mp4` is saved. Nothing stops it
   meanwhile but the corner's Cancel, which comes after 10 s. Cure: closing the panel stops it, or Cancel stands in the
   corner at once; a step chosen by the reader ends it.
3. **Medium: a step's text does not change until its scene is there.** Design §2: "the text changes at once, the old scene
   stays". With a file that takes 5 s, → leaves the text, the title and "1 / 3" as they were; only "Waiting for server..."
   in the corner says that the press was heard. The first opening does it right (`coming`). Cure: the asked step as `told`
   too, or the design changed.
4. **Medium, in Struct\*, older than this work: a story's background is not shown.** `data.load-mvs` of a story with a red
   `canvas`: the look is red, the scene white. `documentBackground` stays false, so the page's background lies over it,
   against `events-and-canvas.md` ("unless … a document of the scene says one"). The state is the same in my build of
   18:28. The stories viewer shows it right.
5. **Low: at 400% zoom the text has one line.** 320 × 256: 113 px scene, 47 px text. Cure: under some 400 px of height a
   tall page gives the scene less, or the whole page scrolls. 320 × 640, 640 × 320 and 600 × 380 (200%) are good.
6. **Low: words for a stranger's address.** "Http://s.test/a.mvsj: the scheme…" (an address with a capital); a private host
   tells the reader of `config.security.app…`; a document `{}` says "Cannot read properties of undefined (reading
   'params')".
7. **Low: links in the text are told by color alone** (no underline until the pointer is there).
8. **Deploy, for the author**: `pnpm deploy:remote` now publishes `stories-viewer/v2/` with the rest, before the design's
   GATE. By reading there is nothing else: v1's folder and names stay, `--only` needs `--out`, and `--out` never pushes.
   When v1's own `VERSION` becomes 2, both go to one folder: refuse equal prefixes.

## Checked and right

- **My two faults**: a first step that goes on, plays, or names a step that names it back: loaded, at step 1, silent, both
  apps answer (in the page also as `cmd: snapshot.next`). An SVG of nested `<use>` or patterns, or with a raster of 15,000 × 15,000
  inside, is a link with why; five others (dashes, filters) do not hold the page up.
- **v1's addresses**: `story-id` (wins, encoded), `story-url` encoded, raw and relative, `data-format` either way,
  `story-session-url` (alone: the page's own words; with a story: Edit, encoded, `javascript:` harmless), empty ones.
  Refused: `http:`, a private host, credentials, `javascript:`. A `#` of no step, or malformed: the first step.
- **A reader's look**: over four steps, a transition and an image, forward and back; the step's own look stays its own; a
  session saved meanwhile has none of it, one opened under it keeps it; an effect the step has too comes back as the
  step's; the person's own `canvas.set` and its undo under it are right.
- **Export**: picture (size, Dark, clear), video (both ends dark), GLB, the story byte for byte. Cancelled halfway: nothing
  saved, the step and its look there. A picture while a step is read is of the scene seen, and does not wait.
- **The composition**: clicks and double clicks change nothing; `selection.set`, `camera.spin`, `measurement.add` and
  `history.undo` links are muted, each with why; `focus`, highlight and `center-camera` links run.
- **Reach**: no overflow at any size, no text under 4.5:1 in either theme (on plain grounds), no control without a name,
  "Step 2 of 3: Two" said, Tab in the order of the page, Escape gives the focus back.
- Not looked at: the published stories beside v1 (PARITY), a real phone, Safari and Firefox, a real screen reader.
