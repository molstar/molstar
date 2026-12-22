## Core

- Integer ids past 2^53 stay exact in `@molstar/core/repr`: bare digits read as a bigint in text, addresses and JSON (a
  whole float past 2^53 is written with an exponent, `{ "$number": "1e+20" }` in JSON). An `integer` param refuses one,
  `long: true` takes ids, and a union picks the member that keeps them exact
- A column of 64-bit ids (`uint64`) in the tree's typed columns, read and written by every codec

## IO

- [Breaking] `parseCryoEtDataPortalNdjson` returns an error with the line's number for a line that is not JSON, where it
  threw a `SyntaxError`

### Migration

Code that caught the throw of `parseCryoEtDataPortalNdjson` checks the result's `isError`.

## Model

- Particle lists of an mmCIF or PetWorld assembly read without their targets skip the targets' sites (1M atoms: 113 → 79
  ms)

## Workspace and tooling

- `version:check` refuses a dependency cycle of any kind, dev dependencies included; the headless engine no longer
  depends on the geometry export extension

## Seq\*

- Long integer ids are compared, filtered, ordered and shown by their digits
