# Plan: slice-9

Work id `slice-9`. The author (2026-12-02), after slice-8's overnight run: "how about we do "slice-9" and describe all
the changes we made this morning after the overnight run ended + do the ligands in the sequence bar? (with the ability
to turn these off from the sequence menu in the scene) etc"; earlier: "we omitted one feature: showing ligands in the
sequence bar! seq* supports this".

Two parts: the morning's fixes after slice-8's close (`13851dd1e`), made in the session from the author's look and
recorded here as done; and one lane, SEQ-LIGANDS.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| slice-1 … slice-8 | the plugin, the views, the extensions, hosts, docs; Prism removed; the last review and fixes | built |
| **slice-9** (this) | the author's look, fixed; ligands in the sequence band | the morning's fixes recorded; SEQ-LIGANDS; then the PR |

## The morning (after slice-8's close, from the author's look; built in the session)

Each a commit on `struct-viewer` with its tests, spec lines and a look in the app (`checklist.md` lists them with
their commits).

## SEQ-LIGANDS

The band shows ligands only through v5's Everything (`SequenceBand.everything`, `sequence.set-everything`): off by
default, and ligands, ions, water and sugars together. Seq\* draws ligands as blocks after the polymers (a chip, or
per heavy atom) and their contacts as arcs to the residues within 4 Å (`packages/seq/examples/src/complex/
ligands.ts`). The lane: ligands in the band by default, each kind turned on and off from the Sequence menus (Scene's
Sequence row and the band's), v5's Everything still reachable, old sessions read. `briefs/seq-ligands.md`.

## How this work runs

The loop is slice-8's: the lane in its own worktree, a fresh review, a fix round on the lane's agent, a `--no-ff`
merge, `merge-checks.mjs`, recorded in `findings.md`, `checklist.md`, `state.md`.

## Done when

- The band shows a structure's ligands by default, and the Sequence menus turn ligands, and the other kinds, on and
  off, each one step; a test per kind; a look in the app.
- The checks green (`merge-checks.mjs --base struct-viewer --full`); the PR to `master` on the author's word.
