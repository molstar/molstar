# PARITY: v1 beside v2

2026-12-25. The six examples and the 14 published stories of `mol-view-stories`, each step on both sides. v1: the build of 2026-12-25 11:18, older than this branch's query and surface
mends. v2: this checkout. **Both sides drew with WebGPU** where it was read (CYP3A4, MotM 300, mvs-features 24; Chrome,
Apple GPU). WebGL was not compared. One moment a step, about 6 s in; by eye, `alphafind` by numbers only.

Shots (scratch, never committed): `stories-v2/par/shots/<story>/<step>-v1.jpg`, `-v2.jpg`, the text `-text.jpg`; published stories
are `p-<name>`; `mom-<story>-<side>-<ms>.jpg` one step over 14 s.

## The same

The pictures of every step not named below, but for moments of an animation and v1's axes and scale bar. Sound: Play,
Pause and Stop do the same to the player. Links: the same steps, by the same words, in the stories whose links were
pressed (audio example, myoglobin, Exosome). No story has a table. Transitions: seen at five moments in CYP3A4 2 and 4 and
MotM 300 2 only; CYP3A4 the same at 14 s (step 4's ligand turned otherwise was a moment of its animation).

## v2 is right, by MolViewSpec's own words

- `molql` 1–3: fewer residues, as the queries say (v1's build lacks the mend).
- `p-mvs-features` 24: the surface is whole; v1's is torn (`back-24-v1.jpg`, `back-24-v2.jpg`).
- `p-mvs-features` 48: "THE END" is drawn; v1 is empty.
- Exosome, "Metabolism": a link to a step the story does not have. v2 mutes it, v1 has a link that does nothing.

## Ours to mend

- [x] **MotM 300 step 2: the camera leaves the step's** (`mom-m300-v1-5000.jpg`, `mom-m300-v2-5000.jpg`). It arrives, then
      a frame of step 1's animation that had waited made step 1's scene again, and its commits asked for the graphics'
      automatic reset, which frames everything. Mended twice: a snapshot drops the frames that wait (engine `_spec`
      §1.3; v1 plays by the engine's animation, which waits), and a camera somebody placed stays (graphics `canvas.md` §1).
- [x] `p-terms-of-entrapment` (118 MB) opens, all 16 steps, 18 s (v1 23 s); pictures of 1, 4, 8, 9, 11–13 and 16 looked at.
- [x] Its steps 11 and 12: meshes colored by a volume (`external-volume`) were in the chains' colors.
- [x] Its step 13: the mesh colored by the volume fades in and stays, no frame throws (v1 never shows it: its frames do).
- [x] Its step 13's camera moves as the document says, at 2 to 6 and 10 to 16 s. It stood still from 1.5 s: each frame's
      ease began again from where the camera was, so on a page that draws no oftener than the frames come none got past
      its start; now each begins where the frame before it ends (engine `_spec` §1.3, any animated camera).
- [x] `p-motm-01`: the narration of steps 2–5 plays, as v1's, each to its own length.
- [x] A picture whose server lets no page read it is a link with why; no published story has one. `cdn.rcsb.org` is none:
      it answers every origin. The links seen here in its place (myoglobin 2, MotM 300 3) were the comparison's own, a
      kept answer without that header.
- [x] Links that name MolViewSpec nodes (`highlight-refs`, `focus-refs`) were muted (Exosome 3–5, MotM 300 1–3), and one
      with both lit nothing on hover.
- [x] A picture that is a link (`[![Hook](cw1.jpg)](!focus-refs=hook)`, MotM 300 1–2) was its source as text.
- [x] Links stayed muted after a step's change; two steps under one key, the second not reached (audio example 3).
- [x] CYP3A4 2, 4, 5: carbon colors with several structures (another lane's mend; 2 and 4 seen again, 5 not).

## For the author

- **The first step's narration** waits for a press in v2 (meant so); later steps' play as the step shows, as in v1.
- v1 marks links that leave the page with "⤴", v2 does not.
- v1 writes a command link as `[label]`, v2 as a button.
- An address of an `.mvsx` without `data-format` opens in v2; v1 needs the parameter.
