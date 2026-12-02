## Struct\*: the sequence band

- The band shows the ligands, a chip each after the chains, for a newly loaded structure; ions, water and branched
  sugars on request. The Sequence row's "…" › Ligands and water toggles each kind (and Everything, v5's mode: every
  kind); the inspector has a switch per kind. A chip's hover and click light and select its ligand as a residue's do.
- The chips follow the chains shown (a chain's own ligands; none with Chains None), an assembly's copies of a ligand
  are one chip with its count (`HEM ×60`) as a chain's are, and a component on several chips is named with its chain
  (`ZN · F`). Every chain apart, a chain's chips follow it in its section.
- Plugin: `SequenceBand.kinds` and `sequence.set-kinds { structure?, kinds }` (`ligands`, `ions`, `water`, `sugars`),
  one undo step; `sequence.set-everything` writes every kind or none. A band saved before this (no `kinds`) opens with
  the polymers alone, as it was; one saved with `everything` opens with every kind.
