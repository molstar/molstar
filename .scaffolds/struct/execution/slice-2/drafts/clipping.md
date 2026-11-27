# Draft: the Clipping section from the core tasks (CLIPPING-2)

For the author's word. Built in `struct/clipping-2`; where it departs from F-CLIP-2's agreed shape it says so.

## The core tasks, fewest steps

Counted from a loaded structure, the section's tab closed; a step is a press (or a selection made).

| Task                                     | v5                                                                                         | Prism                                                                  | Ours before                                       | Now                                                               |
| ---------------------------------------- | ------------------------------------------------------------------------------------------ | ---------------------------------------------------------------------- | ------------------------------------------------- | ----------------------------------------------------------------- |
| A ligand's pocket inside a protein (1TQN heme) | 5+: Components' gear › Clip objects › Add, type, position typed by hand (no from-selection), rotation; or Shift+scroll's camera clip (moves with the view, cuts the heme too) | 4: select, Clip…, Keep the selection whole, Add                       | 4, then Esc to hide the handles                    | 3: select, Clip…, **Front away** (through the selection, facing you, the selection kept whole) |
| A slab through a large assembly          | 3: Settings › Clipping near/far (the camera's: turns with the view); clip objects by number | 6+: Add, shape Box, flip, Position and size › three edges              | 6+, and the handles left over                      | 2: Clip…, **Slab** (a box 12 Å deep through the middle or the selection, facing you, keeping its inside); its depth by a face knob or the Depth field |
| Cut a volume to see inside               | many: the volume representation's own clip params by number (state tree)                  | 2: the volume's row › Clip this…                                       | 2                                                 | 2 (unchanged); the shape strip for another shape                  |
| Hide the front half of a surface (a figure) | 2–3: Settings › Clipping near (the camera's)                                              | 2: Clipping, Add; the handles until the section closes                 | 2, then Esc: the handles stayed after the panel closed | 2: Clip…, **Front away**; closing the section hides the handles, the cut stays |

## The section

```
▾ Clipping                                   2
  Cut
  ▢ Front away      A plane through the selection, facing you
  ≡ Slab            A slice 12 Å deep through the selection
  ◎ Around it       Only what is within 6 Å of the selection      (greyed: "needs a selection")
  ▸ New cuts        Through [Cartoon][Ball & stick]  Keep whole ●
  Cuts
  ▢ Plane 1  Cartoon of Polymer           ⌗  🗑
     [Plane|Sphere|Box|Cylinder|Cone]
     Cut away the other side
     Depth ━━━●━━━━━━  12          (the shape's one size: a sphere's diameter, a box's depth,
                                     a cylinder's diameter, a cone's half-angle; a plane none)
     ▸ Cuts through 1/2  ▸ Kept whole  ▸ Position and size  ▸ In the scene
  ▸ Settings
```

- **The handles end with the section**: they show only while the section is shown (open, its panel showing, the tab
  on) with an active cut. Folding it, opening another section, switching tab, closing or collapsing the panel ends the
  clip tool; the cut stays. Opened again, the cut active before gets its handles back (Prism's). Esc, Done or another
  tool ends the tool for good (reopening shows no handles). The handles' translucent body and a drag's ghost go with
  them. A clip tool turned on while the section is hidden (a command, Clip this…) opens the section.
- **Cut** (the kinds, Measure's pattern: a row each, a press adds): Front away (a plane), Slab (a box keeping its
  inside), Around it (a sphere keeping its inside; needs a selection). Through and Keep the selection whole move into
  **New cuts** (a fold): Keep whole is a switch there, on by default only for a small selection (up to `config.clipping.keepWholeMaxAtoms`, 300 atoms: a ligand, a few residues; a chain off), never for Around it; the hints say when it is on.
- **The editor** gains the shape's one size as a slider, unfolded (Depth, Diameter, Half-angle): a size by number
  without opening Position and size; the drag on the canvas is the handles'.

## Departs from F-CLIP-2

- No **+ Add** footer: the three kinds are the section's actions (Measure's shape). The plain plane is Front away.
- Through and Keep whole fold into New cuts; Keep whole defaults on for a small selection.
- The editor's one size unfolded (F-CLIP-2: in Position and size only).
- The handles' lifetime is the section's (F-CLIP-3 said: while the clip tool is on; the tool now follows the section).

## Asks (the author, 2026-11-27: kept as built, provisional: "we will be iterating on this anyway with the volumes, no?")

1. **Settings › Ghost** (the canvas look's clip ghost, also in the canvas card's Clipping) stays a look: saved, undone,
   exported, shown with the section closed. The brief's "the ghost look follows the same rule" is read as the handles'
   own translucent body and drag ghosts (the screenshot's ellipse is a sphere cut's body), which go with the handles. A
   ghost shown only while editing would make a figure with it impossible; say if that is wanted instead.
2. Slab as one box (one row, one cut, sized by one knob) rather than two planes (two rows that move apart): the box
   keeps it one thing; two planes remain reachable (Front away twice, then flip one).
3. `clipping.add { place: 'slab' | 'around' }` (and `config.clipping.placement.slab`, `.around`): a small amendment to
   the frozen command.
