# Unreleased

## Security

- web requests can no longer use the `_local_` data source (400): it used to take the entry id for a path or URL

## Entry ids

- `idNormalization` config prop (`--idNormalization SOURCE MODE`) to serve requests by legacy (`1abc`) and extended
  (`pdb_00001abc`) PDB ids from the same storage

## Memory and caching

- fix the structure cache leaking every entry (molstar#1816): expired entries are freed, cache hits no longer add
  duplicates, entries are evicted until a new one fits, and nothing larger than the cache is cached
- `cacheMaxSizeInBytes` counts estimated memory, not source bytes (~2.5x the source for BinaryCIF, ~2.8x for CIF, +2 MB
  per entry); default 2 GB (was 2 * 1014 MiB); warns at startup if over half the heap limit
- concurrent requests for an uncached entry share one read with a model's structure and custom properties built once per
  cached entry (were rebuilt on every request)
- PDBe custom properties: API responses are cached per entry (a new key per request never hit and grew the entry)

## Request handling

- new `maxConcurrentJobs` (default 2) caps parallel requests (before, any request that found the queue empty ran at
  once); `maxQueueLength` (now also a command-line option) is enforced: excess requests get 503 with `Retry-After`
- requests whose client disconnected or timed out are skipped; a query-many stops between entries
- graceful shutdown on SIGTERM/SIGINT and `shutdownTimeoutMinutes`: stops accepting requests and finishes the ones in
  flight; `health-check` answers 503 meanwhile
- remote sources (`sourceMapUrl`): new `fetchTimeoutMs` (default 30 s) bounds each attempt including the body (was 500
  ms to the first byte, which failed many RCSB entries, e.g. 3J3Q, 7ARV); network errors are retried
- status codes: 400 for invalid parameters and query-many specs (were 500 or 404); 404 for unmapped sources (was 500)
  and missing remote entries; 502 for a failing remote source; 500 for other failures (were 404)
- `Content-Disposition` file names are sanitized (a `"` or line break broke the response)

## Queries

- JSON query params (POST bodies, query-many `params`, local jobs) are normalized like REST ones: defaults (`radius` 5;
  without it `residueSurroundings` and others found nothing), type coercion (`"5"` → 5, other types 400) and validation
  (`radius` 1–10; 50 took the whole structure); query-many errors name the query's index; a POST without a JSON body no
  longer fails with 500
- fix atom tests with four or more fields (e.g. `label_atom_id`, `auth_atom_id`, `label_comp_id`, `auth_comp_id`)
  matching nothing
- an entry's error no longer writes `model_server_result` and `model_server_params` twice (duplicate categories)
- `sdf`, `mol` and `mol2` without the CCD (`wwpdb` custom property source) say so instead of
  `Cannot read properties of undefined`

## Query-many

- `encoding` is honored (was dropped: `sdf`, `mol` and `mol2` came out as CIF); `sdf` and `mol2` files get one record
  per query
- answered with 400 before anything is sent: `sdf`/`mol`/`mol2` with non-`ligand` queries, `mol` with several queries
  outside a tarball, an unknown `encoding`, no queries, malformed queries
- consecutive queries of one entry share its structure (read once even with the cache off or the entry evicted); the
  event loop gets its I/O phase between queries, so a gone client stops the job and `health-check` is answered
- tar.gz (`asTarGz`):
  - fix archives corrupted by non-ASCII text (a title, an echoed parameter): `Encoder.getSize()` of the text and ligand
    encoders counted characters, not UTF-8 bytes
  - a per-query `filename` names its file (sanitized to `A-Z a-z 0-9 . _ -`, the encoding's extension, unique), e.g. one
    SDF file per ligand instance; default names unchanged
  - the spec's `filename` names the archive (`.tar.gz` appended), always sent as a download; default
    `result_<UTC time>.tar.gz`
  - an empty archive is answered (was left open until the socket timed out); an error after the first entry aborts the
    response instead of ending a valid-looking but incomplete archive

## Local mode (`model-server-query`)

- exits when done (cache timers kept it alive) and reads each input once for all its jobs
- `encoding` per job and `filename` per query, as in query-many

## Documentation and tools

- documentation for the transformation matrix format
- OpenAPI: the query-many spec, its tar.gz response and an example of a ligand's instances as SDF files
- `scripts/profile-memory.mjs` (memory profile of a running server) and `scripts/measure-retained.mjs` (retained size
  per source byte, calibrates the cache estimate)

# 0.9.13

- /surroundingLigands: honor `omit_water=true|false` for REST GET requests (boolean parser previously coerced both to
  `false`)
- /surroundingLigands: stop leaking the asymmetric unit's water chain into the result when `omit_water=true` (water
  residues pulled in via struct_conn covale/metalc edges no longer match every other water in the chain)

# 0.9.12

- add `health-check` endpoint + `healthCheckPath` config prop to report service health

# 0.9.11

# SDF/MOL2 ligand export: fix atom indices when additional atoms are present

# 0.9.10

- /ligand queries: fix atom count reported by SDF/MOL/MOL2 export

# 0.9.9

- /ligand queries: fix behavior for alternate locations
- /ligand queries: handle additional atoms more gracefully
- /ligand queries: better error message for UNL
- /ligand queries: treat deuterium/tritium as hydrogen

# 0.9.8

- fix support for chem_comp_bond and struct_conn categories

# 0.9.7

- add Surrounding Ligands query

# 0.9.6

- optional download parameter

# 0.9.5

- Support molstar_global_model_transform_info category.

# 0.9.4

- bug fix for /ligand queries on metal ions

# 0.9.3

- optional transform parameter

# 0.9.2

- assemblyName in /residueInteraction
- /ligand query
- additional export encoding formats

# 0.9.1

- query-many
- Config overhaul

# 0.9.0

- REST API support.
- Swagger UI support.
- Response schemas.
- Bug fixes.
- Refactored config which can now be provided as a seprate JSON file.

# 0.8.0

- Let's call this an initial version.
