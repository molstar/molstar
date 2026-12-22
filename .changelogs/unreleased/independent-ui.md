## Core

- Integer ids past 2^53 stay exact in `@molstar/core/repr`: bare digits read as a bigint in text, addresses and JSON (a
  whole float past 2^53 is written with an exponent, `{ "$number": "1e+20" }` in JSON). An `integer` param refuses one,
  `long: true` takes ids, and a union picks the member that keeps them exact
- A column of 64-bit ids (`uint64`) in the tree's typed columns, read and written by every codec

## Seq\*

- Long integer ids are compared, filtered, ordered and shown by their digits
