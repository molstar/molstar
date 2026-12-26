# The parts for a stories page: the code read

Read: design §6.1 and §7, `load/described.ts`, `features/snapshots`, `features/audio`, `features/mvs/load.ts`, the
viewer's `narration-bar.tsx`, `page-keys.ts`, `markdown.ts`, `playback.tsx`, `@molstar/ui`'s `Markdown`, `PlaybackBar`
and `announce.ts`. Run: the draft page (`stories-viewer.tsx`) bundled in a scratch folder, in Chrome, every request
answered by the test; `Markdown` as it was at `HEAD` beside the one of now. `load/story.ts` named in the brief is not
there. No file of the repository was changed but this one.

## Findings

1. **High: a story whose first step has no data shows nothing.** `data.load-mvs` answers "Loaded MolViewSpec", the title
   is there, and `models.snapshots.steps` stays empty: no text, no bar, no error. First step empty and second with a
   structure: 0 steps; the other way round: 2. The list is synced on the engine's data events (`followEngineList`), and
   an empty first step changes no data. A title page is a usual first step. Cure: sync after the load, or on the
   snapshot manager's own change.
2. **High: a step's text can stop the tab.** `Markdown`'s new `/ {2,}\r?$/` and `/\s+$/` take time by the square of a run
   of spaces inside a line: 10,000 spaces 81 ms, 20,000 325 ms, 40,000 1.1 s (`HEAD`: 0 ms); a text may be 1 MB, so
   minutes, at each showing. Cure: compare with `trimEnd()`'s length, and trim the paragraph by `trimEnd()`. (`[` and
   `![` without an end are by the square too, before and now: 40,000 in 70 ms.)
3. **Medium: a stranger's SVG gets the page's origin.** A picture is shown from a `blob:` of the page, an SVG with
   `image/svg+xml`. In the `<img>` its script does not run and its outside picture is not asked for; opened in a tab of
   its own (tried with `window.open` on its address, what "Open image in new tab" does) the script ran as the page's
   origin and could read its `localStorage`. Cure: an SVG as a `data:` address, whose origin is nobody's.
4. **Medium: nothing bounds a text's pictures together.** The design says they load as they come into view: 300 pictures
   were all asked for at once, 11 of them in view (`loading="lazy"` comes after the read). Each may be 32 MB, and what is
   read is kept until the page ends, not the step (seen: a step's five were still held three steps on; `dispose` lets go
   of all). Nothing looks at the size in pixels: a PNG of 27 kB, 15,000 × 15,000, is shown, some 900 MB decoded. Cure:
   read as one comes near the view, a bound for a step and for the page, and a bound on width × height before it shows.
5. **Medium: the first step's on-load commands are not run.** A sound the first step asks for (`play-audio`) is not
   opened, and no bar stands there; the same step reached by a key plays it. The engine shows the first step on its own
   path, and only `snapshot.apply` runs them. Design §2 promises the bar, paused. (Nothing is read past the policy.)
6. **Low: why a picture is not shown is told in the wrong words.** One over 32 MB says "larger than the 1 GB this viewer
   reads" (the policy's bound, not the text's); a private host tells the reader "allowed by listing localhost in
   config.security.app.file.hosts"; a redirect says "Resource is not available, or CORS is not allowed"; an SVG that
   starts with `<!DOCTYPE svg` is not known as one and becomes a link with no reason.
7. **Low: a caption can name another address than it leads to.** `![https://rcsb.org](https://evil.test/x.png)`, not
   shown, is a link that reads "https://rcsb.org"; its tooltip gives the reason, not the address. A link of the text can
   do the same, as in any Markdown; here the reader asked for no link. Cure: the tooltip names the host.
8. **Low: Download.** A name keeps a right-to-left mark (`x` + U+202E + `jsvm.mvsj`): `locationName` drops controls, not marks of
   direction. Bytes given by a caller (`data: Uint8Array`) are not copied: written over later, the file has the new ones.

## Checked and right

- **The policy holds**: localhost, `192.168.…`, `[::1]`, a decimal address, `http:`, credentials, `blob:`, `javascript:`
  and `data:text/html` were never asked for or shown; a redirect was refused; HTML named `.png` is a link.
- **The example stories' texts, old and new** (6 stories and 4 files): the same but for MotM 1, where all differences
  are cures: emphasis and a link over two lines, line breaks. Now raw where it was bold: `**p53 **domain`, as in CommonMark. New,
  as in CommonMark: two stray backticks on two lines of a paragraph make code of what is between them.
- **Download**: the same bytes as were read; no query, fragment or password in the name, a proxy's inner address included.
- **Keys**: `pageKeys` acts only with the focus on the canvas and leaves what has Ctrl, Alt or Meta; off by default.
- **Sound**: none on opening. A step's on-load sound starts by itself once a key or a press was made, also when the
  reader had paused it and comes back to the step; v1 does so too, by reading.
- **Bars at 320, 360 and 390 px**: no overflow, buttons 44 px high (the position 40 wide), the narration without its
  time. With the scrubber unfolded the position goes under 368 px, so at 320 and 360 the list of steps too (by reading).

## Second read: the mended code

- **All 8 are mended** (run, but for 8, by reading), and the example stories read as before or better. `marks.ts` takes linear time on 27 repeated patterns of 400,000 characters (64 ms at most). Of 300 pictures 12 are asked for; a step's blobs are let go of at the next one.
- **High, new: a first step whose on-load commands move to another step breaks the load** (`brought`, awaited inside `data.load-mvs`; run in the Struct\* app too). `next-snapshot`: "Aborted.", no steps, and the second step's sound **plays** with no story there. `play-snapshots`, or two steps that apply each other: the tab stops answering. Cure: at the load run no command that changes the step or plays (`snapshot.*`), or run them after the load has ended, with a bound on steps that follow each other; sounds opened, never played, until the person presses.
- **Medium, new: a small SVG stops the tab.** `<use>` of `<use>`, ten each: 882 bytes 0.2 s, 1,067 bytes 2.3 s, one more level no answer in 60 s. Any `<img>` does so, but this one is shown unasked. Cure: count what the `<use>`s come to before it is shown, or refuse nested ones.
- **An SVG otherwise**: fetches nothing (`@import`, a font, `image`, `use`, a frame, `url()`), one of nested entities is not shown. A 15,000 × 15,000 raster inside one is shown, past `maxImagePixels`: low; refuse `data:` rasters inside, or measure them.
- **On-load commands stay the link table's safe ones**: `export.image`, `data.load-url` and a private host's sound did nothing. Four pictures whose server never answers hold up all others until the read's time is over (by reading).
