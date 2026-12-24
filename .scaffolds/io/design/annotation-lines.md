# Annotation lines: a record a line

## Intent

The CryoET Data Portal publishes point annotations as NDJSON, a JSON object a line. The reader (`reader/cryoet/`) gives
them as records in the file's order, for `@molstar/model` to make a particle list of.

## Precedents

- The portal's annotation schema: taken, `point`, `orientedPoint` and `instancePoint` (a point with its instance's
  `instance_id`) as types told apart by `type`.

## Decision

- **A record a line**: an empty line is skipped, each other parsed by itself. Why: a line is the format's unit.
- **Coordinates as written**, in the tomogram's voxels: the file names no unit, so the voxel's size is the caller's,
  given where the list is made.
- **A line of a type the reader does not read is counted**, by its type, in the result's warnings. Why: the portal adds
  types, and a file that opens with less than it holds should say so; the warnings are every reader's, no field of this
  one's.
- **A line that is not JSON is an error with its number**, of the whole file. Why: such a file is damaged or cut short,
  and opened with less than it holds it would look whole.
- **A file with no record the reader reads is an error**, not an empty list. Why: a file of another kind would
  otherwise open as nothing.

## Rejected alternatives

- Columns in place of records: the files hold thousands of points, not millions, and a line may hold a matrix.

## Consequences

- The particle list's builder filters by `type` and takes each type by its name: the rotation of an oriented point, none
  for a point or an instance point.

## Tensions

- The portal adds record types; a reader of a closed union passes over them, and says how many.

## Self-check

The claim: a line is a record. Negated: a record spans lines. That is JSON, not NDJSON: its first line is refused, by
number.

## In the specs

| Decision | Where |
|---|---|
| A file with no record is an error; unread lines are warnings | io › Readers: the contract |
| A record a line; coordinates as written | design-only: the format's own rules |
