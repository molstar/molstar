## ModelServer: query-many bundles

- Security: web requests can no longer name the `_local_` data source, which took the entry id for a path or URL (any
  CIF or BinaryCIF file on the server read, any URL fetched); 400.
- query-many honors `encoding`: `sdf`, `mol` and `mol2` came out as CIF. With `asTarGz`, one SDF (MOL, MOL2) file per
  `ligand` query, named by the query's new `filename`; the spec's `filename` names the archive. Without it, an SDF or
  MOL2 file with a record per query. A bad spec (ligand formats for other queries, an unknown encoding, no queries)
  answers 400 before anything is sent.
- tar.gz entries are sized in bytes: non-ASCII text corrupted the archive from that entry on. `Encoder.getSize()` of the
  text CIF and ligand encoders is the UTF-8 size (`StringBuilder.getByteSize`, new).
- An empty archive is answered (it hung until the socket timeout); an error after the first entry aborts the response;
  consecutive queries of one entry read it once; atom tests of four or more fields matched nothing.
- JSON query params (POST bodies, query-many `params`) get the REST params' defaults, types and validation: without
  `radius`, `residueSurroundings` found nothing; `radius: 50` (REST allows 1–10) took the whole structure.
