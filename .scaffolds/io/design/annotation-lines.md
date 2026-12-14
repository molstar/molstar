# Annotation lines: a record a line

## Intent

The CryoET Data Portal publishes point annotations as NDJSON, a JSON object a line. The reader (`reader/cryoet/`) gives
them as records in the file's order, for `@molstar/model` to make a particle list of.

## Precedents

- The portal's annotation schema: taken, `point` and `orientedPoint` as two types told apart by `type`.

## Decision

- **A record a line**: an empty line is skipped, each other parsed by itself. Why: a line is the format's unit.
- **Coordinates as written**, in the tomogram's voxels: the file names no unit, so the voxel's size is the caller's,
  given where the list is made.
- **A file with no record the reader reads is an error**, not an empty list. Why: a file of another kind would
  otherwise open as nothing.

## Rejected alternatives

- Columns in place of records: the files hold thousands of points, not millions, and a line may hold a matrix.

## Consequences

- The particle list's builder filters by `type` and takes the rotation where a record has one.

## Tensions

- The portal adds record types; a reader of a closed union passes over them.

## Self-check

The claim: a line is a record. Negated: a record spans lines. That is JSON, not NDJSON, and is refused by the parse.

## In the specs

| Decision | Where |
|---|---|
| A file with no record is an error | io › Readers: the contract |
| A record a line; coordinates as written | design-only: the format's own rules |
