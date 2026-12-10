# Core: to do

The decisions still open. One entry each, with a pointer; an entry leaves when it is decided (the spec says so then).

## State (`src/state`, [\_spec](src/state/_spec/README.md))

- **Drop the Immutable workaround once Immutable is fixed.** `TransientTree` gives a map a new owner on the first write
  after deletes (`renewOwner`, [tree.md](src/state/_spec/tree.md) §2) because Immutable's `HashCollisionNode.update`
  shares the survivor's `[key, value]` entry with the source tree, and a later `set` writes into it (seen in 4.3.9,
  5.1.9, 6.0.0-beta.1; known upstream, fixed by the open
  [immutable-js#2279](https://github.com/immutable-js/immutable-js/pull/2279)). When an upgrade with that fix makes the
  canary in `src/state/_test/transient.test.ts` fail, remove `renewOwner`, the `deleted*` flags and the canary, and keep
  the other tests there.

- **Cells for every node of the tree.** The diff does not descend below Null objects and errors, so nodes added there
  have no cell; the dependents' cell pass and `DependencyWaiters` exist for that
  ([dependencies.md](src/state/_spec/dependencies.md) §3). Cells for all nodes (pending, no object) would make invariant
  1 unconditional and remove both.
- **A node evaluated below a Null parent** reports `created` with a Null object, but its cell keeps no object
  (`updateNode`, the parent-Null branch); one evaluated before gets the Null object. Pick one.
- **Dependents one level deep.** A dependent's own dependents are not scheduled in the same pass (`initCells`, "check if
  dependent cells are all proper roots").

## Algorithms (`src/algorithms`)

- **Other aligners.** `algorithms/sequence/needleman-wunsch.ts` (`globalAlign`) is used by `@molstar/model` (`align`:
  SEQRES mapping, superposition) and Seq\*'s examples. A multiple-sequence aligner (the removed Seq\*'s biomsa, Myers)
  comes here when a Mol\* package needs one, with its test and `VENDORED.md` notes.

## Repr (`src/repr`, [\_spec](src/repr/_spec/README.md))

- **A plain-value hook for CBOR's category column.** A reader of plain values gets the typed-array tags from
  `data/cbor`'s `cborColumnDecoder`, but the category column is the tree codec's tag (its block's `+4`), so it reads as
  a `CborTag`. MessagePack's `msgPackColumnDecoder` reads its category extension; a CBOR counterpart needs the block's
  base as an argument. Added when a reader of records in CBOR needs it.
- **Issue dedupe**: fill `count` and `places` (the first ten) for repeated issues.
- **`KindSpec.fallback` acted on**: a reader without the kind uses its fallback.
- **`missing` on integer columns**: a validity list, then `checkLanguage` accepts it.
- **Selection over data read by region**: act on a resolver's `complete: false` and `pending`.
- **A ref resolve pass**: what a ref names, beside its spelling.
- **A kind with a fallback body**: a kind's declaration naming a def as its body, expanded by a reader without the
  kind's implementation; `expand`'s def resolver is its hook.
- **A written-to-derived memo for `expand`**: an override edit rebuilding its instance only, not walking the written
  tree; valid while the expanded hashes of the defs it reaches hold.
- **Register the CBOR tag block with IANA** once the shapes hold through a language's corpus.
- **Unknown CBOR tags passed through as values**, not `repr.codec.cbor.tag`.
- **A chunked (Merkle) column hash**, by hash version, so a streamed `set-rows` rehashes only its chunks.
- **Row-wise merge of columns**: `merge3` of disjoint `set-rows` on one column.
- **Move and rename inference in `diff`**, so its patches class `reparent`, `rename` and `relink`.
- **A use held in an `any` param validated as a use**: today it is a value; its def, arguments and overrides are read
  only by expansion.
- **A `set`'s values read once an object by the patch work**: below `maxNodes` an override's value is read by place (its
  height and normalization; 2^20 places about 150 ms), after it is counted.
- **MessagePack's typed columns aligned** as CBOR's are (a padding count in the ext payload), so its columns decode as
  views by rule, not by chance.
- **JSON and MessagePack depth counted as CBOR's**: the readers' bounds differ by spelling.
- **The ref index's chunks below a child without an id keyed by its old index**: by position, correct; an insert at `k`
  re-walks the siblings after `k`.
- **`patch/lcs.ts` in `algorithms/sequence`**: the bounded longest common subsequence is generic (a public API).
- **A float column's NaN scan lazy**: a view pays an eager scan at decode (0.5 ms per 10^6 rows); a lazy one needs a
  borrowed-column mark, so the view is never written.
- **The heavy S-expression read row's bound under load**: it ran 916–1225 ms against 900 under another process.
- **`def/expand.ts` under 800 lines** (834).
- **A kind that reads as a literal** (`true`, `false`, `nan`, `nil`) passes `KindPattern`, but a child form headed by it
  is read as a literal head and refused (`repr.codec.sexpr.shape`); `checkLanguage` could refuse such a kind.
- **The readers' rate rows under load**: `readForms`' typed row (460 ms bound) ran 474–554 ms at a load of 10–14.
