## Struct\*: the sequence band

- The band shows the ligands, a chip each after the chains, by default; ions, water and branched sugars on request. The
  Sequence row's "…" › Ligands and water toggles each kind (and Everything, v5's mode: every kind); the inspector has a
  switch per kind. A chip's hover and click light and select its ligand as a residue's do; every chain apart, a
  chain's chips follow it in its section.
- Plugin: `SequenceBand.kinds` and `sequence.set-kinds { structure?, kinds }` (`ligands`, `ions`, `water`, `sugars`),
  one undo step; `sequence.set-everything` writes every kind or none; a band saved with `everything` opens as every
  kind.
