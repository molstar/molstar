# RCSB: the Struct\* entry

`@molstar/rcsb-extension`'s Struct\* entry: the wwPDB validation report through RCSB PDB. The engine part
(`validation-report/`: the property, the themes, the clashes representation; its hover lines in `labels.ts`) is v5's,
but for a structure of several models: each by its own report (`color/by-report.ts`, `ClashesProvider`), which every
reader of the property attaches for all of them. This spec is for the Struct\* code (`src/struct-plugin.ts`,
`src/struct/`); code comments cite its sections.

## Plugin part

- **Lazy** (plugin › Extensions › Lazy): the stub declares the three themes (Geometry Quality, Density Fit, Random Coil
  Index in Validation; `applies` v5's: a PDB entry not integrative, density fit for X-ray with a map, random coil index
  for NMR), v5's three presets (`ext:rcsb-geometry-quality`, `ext:rcsb-density-fit`, `ext:rcsb-random-coil-index`, v5's
  ids as aliases; the automatic look colored by the theme; applying where v5's `isApplicable` does, by the structure's
  facts: one model of a PDB entry, the density fit for X-ray with a density map, the random coil index for NMR, from
  `StructureFacts.experiment`), the hover line `rcsb.validation`, and the commands. A pick of a theme or a preset loads
  the part.
- **The engine hook** registers v5's property (auto-attach off, v5's default) and its query symbols, the three themes
  (each fetches the report, wwPDB's XML, when applied: the engine's asset manager, judged in the applying run's scope)
  and the clashes representation (`rcsb-clashes`). Undone with the part.
- **The hover lines** are v5's (geometry quality, real-space R Z-score or correlation, random coil index), once the
  report is attached.
- **The report's tracks** (plugin › Sequence › Tracks; `tracks.ts`): "Geometry issues" (`rcsb.geometry`, the issues'
  count, its cell their names), "Density fit" (`rcsb.density-fit`, RSRZ; a residue without one says its RSCC, as the
  hover line, and has no bar) and "Random coil index" (`rcsb.random-coil-index`), in their themes' colors, offered where
  the themes are, their cells the hover lines' words (`issuesText`, `scoreText`). Added by the person: the first shown
  fetches the report, once for the three. Clashes are pairs of atoms: no track, their count is in the geometry issues.
- **Commands**: `rcsb.show-clashes { structure }` (a step: v5's geometry preset's component "Clashes", ball and stick
  colored by geometry quality and the clashes; the geometry preset runs it after its look; shown already, a rerun
  changes nothing) and `rcsb.select-clashes { structure }` (a view: v5's "Residues with Clashes" as the selection). Each
  fetches the report first through the run's asset manager; a structure that is not a PDB entry is refused, nothing
  read.
- **Not reachable yet**: v5's `autoAttach` and `showTooltip` switches, its base URL, and a report from a file (the
  property's `source: file`): a lazy part's `settings` are not applied (plugin › Extensions); the defaults are v5's. The
  clashes representation is in the representation catalog only once the part is loaded (a stub declares no
  representations).
