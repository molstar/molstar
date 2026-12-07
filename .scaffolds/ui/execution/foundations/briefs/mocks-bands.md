# Lane MOCKS-BANDS: bands along the content's edges

**Model**: strong. Shared rules: [README](README.md). Beside you: MOCKS-SHELL-2 (`mocks/shell/`) and MOCKS-DOCKING-2
(`mocks/docking/`); take nothing from them; your folder is `mocks/bands/`.

**Why**: the authors at gate 0b (2026-12-05): "we need a more generic concept for "over the canvas" thing (even though
its a separate panel) like for the "sequence" in the viewer". The draft adds bands
([design/shell.md](../../../design/shell.md) D10, its Defaults and Configuration; [design/docking.md](../../../design/docking.md)
L2's `band` target, L3's content compass).

**Read first**: D10; D1 (the free rectangle), D4 (placements), D6 (the hover relay); `packages/ui/src/stage/_spec/README.md`
§2 (the band slot, its backdrop and fade, `topInset`); `packages/ui/src/shell/_spec/README.md` §2.1 (`top`, `TopMode`)
and §3.3 (fit). Compose `Stage`/`StageModel` for the content; fake the shell's part in the mock.

**Items**, a commit at each (folder `mocks/bands/`):

1. **Edges**: a stand-in canvas of shapes with bands: a "Track" (a strip of coloured cells under a ruler) at the top, a
   "Scale" at the bottom, a "Colour bar" at the right; a menu per band moves it to another edge; a refused edge greyed
   with its reason. Two bands stacked at one edge in their order. Proof: story, twin.
2. **Over or push**: a switch per band; `over` keeps the canvas's size and insets the free rectangle (drawn as an
   outline, the canvas's centre marker sliding into it), the backdrop fading over 24 px with the pointer passing
   through the fade; `push` makes it a pane at that edge with its hairline, the canvas's box shrinking. Proof: twin
   (canvas size kept in `over`, the free rectangle's inset, the box shrunk in `push`).
3. **Fit and size**: the band takes its content's height (a button adds a track row), at most 0.4 of the main area
   then scrolls inside; a drag on its inner edge sets a kept size; a double-click fits again. Proof: twin.
4. **Little chrome and fold**: no header; the title, menu and fold at its end on hover or focus and on right-click;
   folded, one 24 px line along its edge. Proof: twin.
5. **Hover**: the pointer over the Track's cells drives the stage's hover label ("Cell 42"). Proof: twin.
6. **By drag**: drag a band's title (or a stand-in tab "Track" from a side panel) over the content: the compass's inner
   guides (beside) and outer guides (band) at each edge, with pictograms and labels ("Band at the top"); dropped on an
   outer guide it becomes a band there. Proof: twin (a drop on a band guide).
7. **Look**: 1440 × 900 and 800 × 600, light and dark, a dark canvas too (the band's ink follows it), real pointer;
   screenshots in the report.

**Stop when**: as the README says.
