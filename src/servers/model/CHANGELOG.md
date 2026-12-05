# 0.9.14
* update documentation for transformation matrix format
* add `idNormalization` config prop to serve requests by legacy (`1abc`) and extended (`pdb_00001abc`) PDB ids from the same storage
* fix the structure cache leaking every entry (molstar#1816), see molstar#2079; operators note: `cacheMaxSizeInBytes` now counts approximate memory (about 2.5x the source size), requests run at most `maxConcurrentJobs` (new, default 2) at a time, a full queue answers 503, failures answer 400/404/500/502 (were all 404), remote sources get `fetchTimeoutMs` (new, default 30 s)
* query-many: `encoding` honored, a `filename` per query in tar.gz, entries sized in bytes; web requests can no longer name the `_local_` data source (security); JSON params validated as REST ones, see molstar#2084

# 0.9.13
* /surroundingLigands: honor `omit_water=true|false` for REST GET requests (boolean parser previously coerced both to `false`)
* /surroundingLigands: stop leaking the asymmetric unit's water chain into the result when `omit_water=true` (water residues pulled in via struct_conn covale/metalc edges no longer match every other water in the chain)

# 0.9.12
* add `health-check` endpoint + `healthCheckPath` config prop to report service health

# 0.9.11
# SDF/MOL2 ligand export: fix atom indices when additional atoms are present

# 0.9.10
* /ligand queries: fix atom count reported by SDF/MOL/MOL2 export

# 0.9.9
* /ligand queries: fix behavior for alternate locations
* /ligand queries: handle additional atoms more gracefully
* /ligand queries: better error message for UNL
* /ligand queries: treat deuterium/tritium as hydrogen

# 0.9.8
* fix support for chem_comp_bond and struct_conn categories

# 0.9.7
* add Surrounding Ligands query

# 0.9.6
* optional download parameter

# 0.9.5
* Support molstar_global_model_transform_info category.

# 0.9.4
* bug fix for /ligand queries on metal ions

# 0.9.3
* optional transform parameter

# 0.9.2
* assemblyName in /residueInteraction
* /ligand query
* additional export encoding formats

# 0.9.1
* query-many
* Config overhaul

# 0.9.0
* REST API support.
* Swagger UI support.
* Response schemas.
* Bug fixes.
* Refactored config which can now be provided as a seprate JSON file.

# 0.8.0
* Let's call this an initial version.