# PDBe: the Struct\* entry

`@molstar/pdbe-extension`'s Struct\* entry: the structure quality report (wwPDB validation through PDBe), the preferred
assembly and the domains. The engine part (`structure-quality-report/`, `preferred-assembly.ts`, `struct-ref-domain.ts`)
is v5's and stays as it is. This spec is for the Struct\* code (`src/struct-plugin.ts`, `src/struct/`); code comments
cite its sections.

## Plugin part

- **Lazy** (plugin › Extensions › Lazy): the stub declares the theme (`pdbe-structure-quality-report`, "Structure
  Quality Report" in Validation; `applies`: v5's `isApplicable`, a model of a PDB entry), the hover line `pdbe.quality`
  and the reads `pdbe.preferred-assembly` and `pdbe.domains`. A pick of the theme (`representation.color-by`, a preset,
  a document naming it) loads the part. The loaded part is `src/struct/plugin.ts`.
- **The engine hook** registers v5's property (auto-attach off, v5's default) and its theme; the theme fetches the
  report for the entry when applied (v5's `ensureCustomProperties`), through the engine's asset manager, which the read
  policy judges in the applying run's scope (plugin › Security). Undone with the part.
- **The hover line** is v5's (`Validation: No Issues`, `Validation: clashes, …`) for the first atom's residue, once the
  report is attached (v5's `showTooltip`, on).
- **The reads** (`effect: 'read'`, no step): the preferred assembly (the file's `pdbe_preferred_assembly`, else PDBe's
  entry summary: the preferred one, else the first; v5's `asmNameFromJson`) and the domain ranges (the file's
  `pdbe_struct_ref_domain`, else PDBe's sequence domains: v5's `fromPDBeJson`), through the run's asset manager.
- **PDBe's sources** (the PDB entries' Updated (bcif), Updated and Archival files) are the plugin's own load config
  (`data.entries.pdb.servers.pdbe`), not this extension's.
- **Not reachable yet**: v5's `autoAttach` and `showTooltip` switches and the server URL (a lazy part's `settings` are
  not applied: plugin › Extensions); the defaults are v5's.
