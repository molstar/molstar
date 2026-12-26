# Code review: waiting states, the focus over a load, the extensions' tracks (2026-12-24)

By a fresh reader, on the uncommitted work; small tests on synthetic tracks, no real membrane or NMR entry, no browser. Sound: the focus
over a MolViewSpec load; the tracks' words and scales against their 3D labels; the waiting states but for the rows below.

| # | Failure | State |
|---|---|---|
| 1 | After a switch of model, a track's bars are the old model's, its words the new one's | fixed |
| 2 | A track read from coordinates (the membrane) shows the first copy's on every copy of an assembly | fixed |
| 3 | A track that failed for one structure is not asked for another, and nothing says so | fixed |
| 4 | By reading: a failed `volume.get-streaming`, or a node that cannot be read, stays "Loading…" | fixed |
| 5 | The animation test that fails: the test's fault, the viewer is still starting when it spies | fixed |

State: fixed. Beside them: an assembly set now changes the band's copies; what a person changed in Seq\* stays when the same structure is described
again; PDBe's quality report is read per model (every NMR model showed the first one's). Tried on 2N9L and 1C3W. Checked again: the five hold, and nothing
is described while frames play. New, one cause: a person's edits of the band are not tied to their structure (another entry under the same ref, a session
opened, another structure shown and back). One design, built: kept by structure (its entry and
sequences), saved in the session. Read a third time:
showing a second copy shortened the first one's edits, and four smaller faults; the rule is now that showing never changes an edit. Fixed, and
the rule holds. Since then: a selection, focus or
highlight ends when another entry stands under its ref; the random test covers all operations; seen in Chrome on 1CBS, 2N9L, 2OCJ and 1TUP, light and dark, wide
and narrow (the lens ran off a narrow page: fixed). Fixed since: a measurement over
another entry, the 3D label after another copy is shown, narrow pages, a track named by its id, the "1" over a ligand. The ruler's numbers (the author, 2026-12-24): "keep the file numbers, but make it configurable"; a tooltip shows both where they differ. Built; being read by the same reviewer.

Fifth read (2026-12-25), the numbers and measurements. The ruler and both numbers hold. Not: a measurement knows its atoms by index, so the same entry re-exported, with
fewer residues, another ligand or another assembly is measured on other atoms; a selection by author numbers grows over an assembly switch (fusions); a typed
chain letter can be another chain's. In a fix lane: atoms known by chain, residue and name, one identity for all of them.

Built the same day: one identity (`selection/places.ts`), atoms by their names, for measurements, selection, focus, hover and marks. A selection made on the model stays on
one copy in an assembly (before, it spread). Being read by the same reviewer.

Sixth read: the cases hold; new and worse, in small molecules atoms share names, so a measurement is wrong as soon as it is made; a generic entry id counts as one entry. In a
fix lane: names are read only on another structure, with the place among equals; the same id needs the same sequences; a property test.

Fixed the same day: the bundle on its own structure, the place among namesakes elsewhere, sequences for the same entry; a property test (right or hidden). Last read under way.

Seventh and last read: held under a second generator. Two fixes left, then closed: a water's O becoming the whole water once hydrogens are added; ligands and waters found
between PDB and mmCIF of one entry.

Both fixed 2026-12-25, and address lists keep their chain (`B:120,248,273`): closed.
