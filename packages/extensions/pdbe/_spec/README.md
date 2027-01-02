# PDBe: the Struct\* entry

`@molstar/pdbe-extension`'s Struct\* entry: the structure quality report (wwPDB validation through PDBe), the preferred
assembly and the domains. The engine part (`structure-quality-report/`, `preferred-assembly.ts`, `struct-ref-domain.ts`)
is v5's, but each model of a structure has its own report, v5's only its first. This spec is for the Struct\* code
(`src/struct-plugin.ts`, `src/struct/`); code comments cite its sections.

## Plugin part

- **Lazy** (plugin › Extensions › Lazy): the stub declares the theme (`pdbe-structure-quality-report`, "Structure
  Quality Report" in Validation; `applies`: v5's `isApplicable`, a model of a PDB entry), the hover line `pdbe.quality`
  and the reads `pdbe.preferred-assembly` and `pdbe.domains`. A pick of the theme (`representation.color-by`, a preset,
  a document naming it) loads the part. The loaded part is `src/struct/plugin.ts`.
- **The engine hook** registers v5's property (auto-attach off, v5's default) and its theme; the theme fetches the
  report for the entry when applied (v5's `ensureCustomProperties`), through the engine's asset manager, which the read
  policy judges in the applying run's scope (plugin › Security). Undone with the part.
- **The hover line** is v5's (`Validation: No Issues`, `Validation: clashes, …`) for the first atom's residue, once the
  report is attached (v5's `showTooltip`, on). A model the report does not hold, while it lists others of the file, is
  "Not in the report" in the line, the track's cell and the classic label, and the theme's grey (v5 said No Issues,
  green): nothing is known of it. So is a coarse element.
- **The issues track** (`pdbe.issues`, "Quality issues", plugin › Sequence › Tracks): how many issues a residue has, a
  bar in the theme's colors (none: no bar), its cell their names as the hover line says them
  (`StructureQualityReport.issuesText`). For a PDB entry; added by the person, never on by itself: the report is fetched
  for it (the file's own category first).
- **The reads** (`effect: 'read'`, no step): the preferred assembly (the file's `pdbe_preferred_assembly`, else PDBe's
  entry summary: the preferred one, else the first; v5's `asmNameFromJson`) and the domain ranges (the file's
  `pdbe_struct_ref_domain`, else PDBe's sequence domains: v5's `fromPDBeJson`), through the run's asset manager.
- **PDBe's sources** (the PDB entries' Updated (bcif), Updated and Archival files) are the plugin's own load config
  (`data.entries.pdb.servers.pdbe`), not this extension's.
- **Not reachable yet**: v5's `autoAttach` and `showTooltip` switches and the server URL (a lazy part's `settings` are
  not applied: plugin › Extensions); the defaults are v5's.
