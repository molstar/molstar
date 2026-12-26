# LENS lane: a Seq* lens, and the sequence view's way back

Read at cf97bca87. Marks: `seen` (I ran or measured it), `read` (code or spec), `guess`. The app was not driven: the
Browser pane is another lane's. No repository test or build was run. The design is in
`the tenth slice of Seq*, `drafts/lens.md``.

Paths: `seq/` is `packages/seq/`, `struct/` is `packages/struct/`.

## 1. Findings

**LENS-1. Clearing a focus does not zoom the sequence back** · failure · small · struct-plugin, seq-viewer · `read`
The band's adapter drops a cleared focus: `if (!f || …) return` (`struct/plugin/src/features/sequence/structure-side.ts:148`).
Seq*'s contract cannot say it either: `onFocus?(fn: (target: T) => void)` (`seq/viewer/src/link-host.ts:46`), where
`onHover` and `onSelect` beside it take `null`. So both need a change. The jump is already on Seq*'s history, and `ViewModel`
already knows whether a hand moved the view since (`seq/viewer/src/models/view.ts:552-559`), so going back is cheap.

**LENS-2. No visible way to show the whole sequence** · confusing · small · struct-viewer · `read`
`view.fit` (key `0`) and `view.back` (Alt+Left) exist in the engine. In the band the only visible way is a double-click
on the rail (`struct/viewer/_spec/scene.md`, Sequence, Brush). The "…" menu has tracks, style, colors, chains, ligands,
follow and legend, but no fit, back or zoom (`struct/viewer/src/views/sequence/sequence-menu.ts:150-262`).
"Fitted" is private to `ViewModel` (`view.ts:494`, `:1030`), so no control can know when to show.

**LENS-3. Zoomed out, a residue cannot be read, and nothing helps at the pointer** · confusing · normal · seq-core,
seq-viewer · `read`
Letters need 10 CSS px (`seq/core/src/render/config.ts:525`). By arithmetic a chain of some 140 residues in a 1,200 px
band is already under that (`guess`: the app was not measured). No lens, magnifier or loupe exists or is designed in
`packages/seq` or `.scaffolds/seq`. The band has no hover card (`struct/plugin/src/features/sequence/runtime.ts:120-157`);
the only words are the stage's label, by default in the canvas's bottom right corner
(`struct/viewer/src/spec.ts:537`), which can be far from the band.

**LENS-4. Double-click on a residue: Seq*'s zoom and return are off in the band** · confusing · small · struct-plugin · `read`
It is bound to `null` for cell, item, row, column and track (`runtime.ts:146-157`), so the plugin's own double-click
focuses. Seq*'s "a second double-click goes back" (`view.focus`, `view.backOnFocused`) went with it. LENS-1's `null`
gives it back if the plugin's double-click on what is focused clears the focus; I did not check that it does.

**LENS-5. The band has no loading and no failure state** · failure when it happens · small · struct-viewer · `read`
Its chunk is loaded with `.then` and no catch (`struct/viewer/src/views/sequence/sequence-band.ts:69`, `:86`): a failed
load leaves an empty band and an unhandled rejection. A mount without a 2D canvas only sets `data-unavailable`
(`band-view.ts:160-161`). This is a case for the general async primitive (item 5).

**LENS-6. Two numbers for "a letter is readable", one of them dead** · polish · small · seq-viewer · `read`
`ViewerConfig.density.letterMinPx` 7 and `dotMinPx` 2 (`seq/viewer/src/config.ts:28-30`, `:351`) are read by no code;
the renderer uses `density.letters` 10. The spec's table documents them as if they worked
(`seq/viewer/_spec/commands.md:405`). An integrator who sets them sees nothing happen.

**LENS-7. "Settled" is one flag for the whole store** · core detail to fix before a lens · small · seq-core · `read`
Any pending tile makes `DataStore.settled` false (`seq/core/src/data/store.ts`, `_updateSettled`), and the view's frame
and legends read it (`seq/viewer/src/viewer-frame.ts:177`, `:233`). A lens reading by region would keep unsettling the
view it lies over.

## 2. The general patterns

**A. The lens = a navigator inverted.** A DOM-free `LensModel` lays out a few spec tracks at a small window under the
pointer, with a core `Renderer` of its own over the viewer's store, tokens, images, color domains and emphasis.
- Reused: `resolveViewNode`, the `NavigatorPicture` contract, `Renderer`'s `domains` and `images`, the hover model, the
  hover card's surface, `placeCard`, its lazy chunk.
- New: `LensPicture` and its registry entry `lens-picture`; the `lens` behavior; `HoverCardPort.lens`; an `ambient` wanter.
- Applies to: tracks and blocks (Struct*'s band, complexes), alignments, grids and matrices, plasmid and genome rings
  (the hover already names the block's system and position, so a ring needs no code of its own), Rondo by its own picture.
- Affordable, `seen`: with 3 tracks and 32 cells, a window move lays out in 0.033 ms at the median and 0.12 to 0.15 ms at
  p99; it allocates 5 to 8 kB, whether the chain has 2,000 or 35,000 positions; the same window again, 2 B. Layout only,
  no canvas drawing, on built libraries of 2026-12-19 (older than HEAD). Script: `lens/m.mjs` beside this file.

**B. The way back.** Every thing that moves a view for the person can be undone by its own opposite, and by one control.
`onFocus(target | null)`; `focus.cleared: back | fit | keep`; `ViewModel.fitted`; "Show the whole sequence" where
there is something to reset. The same shape fits the 3D camera (focus, clear, reset view).

**C. One surface at the pointer.** Card, lens and a host's caption are parts of one floating surface, never three.

## 3. Rules and designs it changes

- `struct/viewer/_spec/scene.md`, Sequence: the band has "no head and no controls of its own"; "Why no controls: the
  canvas stays clean". A reset button in the band's hover chrome bends it. The comment in `runtime.ts` calls the rail
  "its only zoom control".
- `.scaffolds/seq/design/ux-foundations.md:277`: "one card, never stacked". Kept, but the card now may hold a picture
  that shows after 150 ms and follows, where the card waits 500 ms.
- `scene.md`, Hover label: "the band and the canvas name a residue the same way, in one place". Kept while the lens has
  no words; strained when the label is set to the cursor (Q3).
- `seq/viewer/_spec/commands.md`, Host link: a focus has no cleared form. Changed.
- `seq/viewer/_spec/commands.md`, Configuration: `density.letterMinPx`, `dotMinPx` removed (a breaking config change).
- `seq/viewer/src/viewer-extend.ts`: a behavior with a part over the canvas "is composed, not registered late". Kept: the
  plugin lists the lens headless, and the band mounts its surface.

## 4. Questions for the author

1. **On by default?** Recommended: yes in Struct*'s band and the standalone viewer, off in the minimal one.
2. **Very long chains and genomes: always letters, or steady?** At 29 residues a px, 32 letters jump entirely with each
   px of travel. Recommended: steady (`steadyPx` 8), so there the lens shows features and bands instead of letters.
   Judge it on a mock.
3. **The hover label set to "cursor"**: recommended: over the band, the label's text becomes the lens's caption. The
   alternative is two things near the pointer.
4. **Clearing a focus: back or fit?** Recommended: back to the view before the first focus, and nothing if the person has
   moved the view since. Fit would throw away a zoom made by hand.
5. **May the band have one button?** Recommended: yes, "Show the whole sequence" beside "…", shown on hover and only
   while zoomed, plus the menu item.
6. **Pinning and pointing into the lens**: recommended: not in the first build; `lens.zoom` takes the view there and Back
   returns.

## Not verified

- Precedents in other tools: none found, not ruled out.
- IGV, JBrowse and AliView: no lens found, not ruled out.
- The lens on rows, grids and rings: reasoned from the code, not tried. Touch: not tried.
- Drawing cost, and the cost of moving a floating surface each frame: not measured.
