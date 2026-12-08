# Column ranges: a patch sets some rows of a column, dense or sparse, with its inverse, as a value change of those rows

## Intent

Bulk values live in typed columns under one node (§bulk-data-not-nodes): positions, states, colours, a value a row.
Without it, editing a few rows is a `set` of the whole column: the patch carries every row, its inverse every old row, and a
holder sees "the column changed" with no idea which rows. A **`set-rows` op** carries only the rows written, its
inverse only the rows it overwrote, and `Changes` says which rows, so a holder re-runs only what read them (R9).

## Precedents

- Apache Arrow's and NumPy's slice assignment: taken, a write addressed by a row range or an index array, typed as the
  column; not taken, broadcasting and strides.
- Operational transforms on text (an edit as a range and its contents): taken, the range as the op's payload and its
  inverse as the overwritten contents; not taken, inserts and deletes of rows (a length change is a whole `set`).
- `@molstar/core/data/int`'s `OrderedSet` (an interval or a sorted array): taken as the in-memory row set.

## Decision

### K1 The op

```ts
// @molstar/core/repr/patch
export interface SetRowsOp {
  readonly op: 'set-rows';
  readonly at: Address;
  readonly key: string;
  readonly where?: Where;
  /** Inside the key's value, to a column of a table or a record: `['x']`; absent, the value is the column. */
  readonly path?: readonly (string | number)[];
  readonly rows: OrderedSet;        // an interval (dense) or sorted unique rows (sparse), all within the column
  readonly values: Column;          // one value a row, in the rows' order, of the column's element type
}
```

- **What it writes**: the column at `key` (and `path`) gets `values` at `rows`; its length never changes (a length
  change is a `set` of the whole column). A category column takes a category column's values, and its dictionary is
  made canonical again (first use, no unused entry). Written floats' NaNs are the canonical NaN.
- **Refused** (`repr.patch.rows`): no column there, another element type, a row out of bounds, rows not sorted and
  unique, `values` of another length. All or nothing, as every op.
- **The inverse** is a `set-rows` at the same rows with the values it overwrote, copied before the write.
- **Its patch tree**: `(set-rows :at /a :key pos :from 10 :count 3 :values (:$column float32 :values [...]))`, or
  `:rows (:$column int32 :values [...])` for sparse rows; read back by `patchFromNode`.

### K2 Ownership, normalization, validation, changes

- **Copy once a patch**: the first `set-rows` on a column in a patch copies it into the draft (the tree never mutates a
  column it owns); later ops of the same patch write into that copy; `finalize` gives the copy to the new root, its
  hash computed on first use as any column's.
- **With a language**: `values` normalized to the declared column type (a plain list typed); the written values
  validated against the column's declaration (range, missing), never the whole column.
- **`Changes`**: a `params` entry for the key with `rows` (the union of the rows the patch wrote, an `OrderedSet`);
  classed `value` with those rows ([change classes](change-classes.md)).
- **`diff` and `merge3`**: unchanged in this slice: `diff` writes a changed column as a whole `set`, so `merge3` sees
  one key (two different writes conflict, as any `set`).

## Configuration

None: the op has no options; a bound on the rows a patch writes is `maxOps`'s neighbour, measured first.

## Rejected alternatives

- **A `set` with a column view of the rows**: a view shares the old column's buffer, so the tree would own memory it
  did not get.
- **Inserting and removing rows**: shifts every later row's meaning; a length change is a whole `set`.
- **Chunked persistent columns now**: a range write would cost the range, not the column; but every column's hash,
  equality and codecs would change. Carried (Tensions).

## Consequences

**Fits**: the patch's draft (made, origin and finalize), `Changes`'s `params` entry, normalization by `normalizeValue`,
the patch conformance suite (a case per element type, dense and sparse, with its inverse), `OrderedSet` for rows.

**Changes a public API**: the `set-rows` op in `Op`; `ParamChange.rows` (`repr/schema`); the patch language's
`set-rows` kind; `repr.patch.rows`. Additive.

**Order**: independent of the atoms and remarks; with [change classes](change-classes.md) for `rows`.

**Risks**:

- *Hashing*: the new column is hashed whole on first use, so a holder that hashes after every write of a few rows
  pays the column (10^7 float32: about 40 MB a hash). A pose stream at frame rate cannot; chunked column hashing is
  the answer, and it moves every column's hash (a hash version): carried as a tension (the authors, 2026-12-08: "agree the rest as recommended").
- *Copy cost*: one copy a column a patch (10^7 float32: about 40 MB copied); a stream writes many patches. Measured in
  the heavy lane; a holder batches writes into one patch.
- *Category columns*: re-canonicalizing the dictionary is O(rows) of the column on every write that adds a value.
- *Round trips*: the patch tree's `values` and `rows` through every codec (columns tagged), and `inverse(inverse(p))`.

**Performance representatives**: `set-rows` of 1,000 dense rows into a 10^7-row float32 column, apply without hashing
under 20 ms (heavy, `itWithin`); 1,000 sparse rows the same; quick representatives at 10^4 rows.

## Tensions

- **Column identity by bytes against cheap writes**: the hash covers the whole column, so its cost is the column's.
  Carried: a chunked (Merkle) column hash, by a hash version, when a holder streams writes.
- **Two writers on disjoint rows**: `merge3` conflicts them as one key. Carried: a row-wise merge when collaboration
  on columns needs it.

## Self-check

- **The claim**: a patch can carry a few rows of a large column, and its inverse and its `Changes` say only those rows.
- **Negated**: if the tree let columns be shared and mutated, a write could cost nothing and a revision would no longer
  be immutable.
- **What the negated world explains**: the copy once a patch and the whole-column hash; their cost is the tension
  carried.

## In the specs

| Decision | Where |
|---|---|
| The `set-rows` op, its refusals and its inverse | repr › Patches |
| Copy once a patch; normalization and validation of the written values; `ParamChange.rows` | repr › Patches |
| `diff` and `merge3` unchanged for columns | repr › Merge |
