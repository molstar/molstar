## Core: `repr` for languages on the tree

- `@molstar/core/repr`: the S-expression printer's cost is linear in its output (a subtree's one-line width measured
  once, never re-flattened at each level), and `float32Text` finds a float32's shortest text without string round
  trips; the text is byte for byte the same (every float32 bit pattern checked). A column of 10^6 float32 triples:
  7.2 s → 0.74 s; 10^5 nodes of seven float32s: 23 → 4.5 µs a node; `float32Text` 2.1 µs → 0.17 µs a value.
- `@molstar/core/repr`: a unit may open with `/` then a letter, a rate (`0.01/h`, `5/s`): under the `typed` dialect
  the word reads as a quantity of unit `/h`, where it read as a symbol (`1/2` and `94/` stay symbols); the printer
  writes it back bare. The JSON, MessagePack and CBOR codecs accept such a unit in a tagged quantity.
- `@molstar/core/repr/schema`: `KindSpec.idIsHead`, a section's id implied by its head: the S-expression printer
  writes `(cell …)` for a node of kind `cell` whose id is `cell` (on the tree's own nodes, the root and its children
  down; any other id prints, and a node held as a value writes its id), and a reader told the kinds
  (`ReadOptions.idIsHead`, from `idIsHeadOf`; `sexprCodec({ language })` tells its own) gives such a node its head as
  its id when none is written. `checkLanguage` takes it on a kind that is an id, with
  `ids: 'required'`, and no data form. Additive: a language that declares none prints and reads as before.
- `@molstar/core/repr/tree`: `isUnder(a, prefix)`, whether an address is at or below another, exported.

## Core: asset errors and gzip bounds

- `@molstar/core/util/data-source` (re-exported from `util/assets`): a download answered with a failing status, whole
  or by range, rejects with `HttpStatusError`: its `status`, `code` `'http-status'` and `source` URL; the message is
  unchanged (`Download failed with status code 404`).
- `@molstar/core/util/zip`: `ungzip` bounds its output on every path by what the stream's size can hold (deflate's
  ~1032×) and an optional `GzipLimits.maxBytes`: a declared size past the bound is never allocated, and an output the
  JS inflater grows (a size that lies, plain members) stops at it. Before, a stream whose size the platform's decoder
  refused was inflated without a bound.
