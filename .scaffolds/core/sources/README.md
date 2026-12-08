# Sources

What the core work is drawn from (§sources). Each source says what it is, what we take, what we leave and why.
Sources point at the designs, never the other way (§self-contained); the designs restate every idea taken as `repr`'s
own need, in its own words (manifest, §core-own-terms). The drafts named here are in the open work folder (`slice-1`);
agreed, each is a design in [design/](../design/README.md).

## The table

| Source | What it is | What we take | What we leave, and why |
|---|---|---|---|
| **A modelling language on the tree** (read as input, never cited) | a language of expressions written on `repr`: a spec is data an engine evaluates, spelled in three interchangeable spellings with equal hashes, extended by declarations that are themselves data, edited only by patches whose kind of change an engine reads to rebuild the least | the mechanisms, restated in [Needs](#needs-restated): atoms a schema-free reader keeps apart from strings (a symbol, a quantity as written, an address, bytes); remarks kept in every spelling and outside the hash of meaning, with a second hash over them; a binary spelling whose tags are open; the S-expression stored, with its comments; the kind of each change read from a patch; a `set` on a range of a column; addresses relative to a node; definitions with typed parameters, exposed names and overrides | its language layer: its node model (a head, arguments and attributes, an id as a first argument) and the mapping to `repr`'s node; its kernel, namespaces, versions and must-understand rule; its hash's version prefix; its history entries, transactions and tags; its overlays and overlay documents; activation and alternatives; its front matter; its units table; the change class of a resolution (outside the tree). Why: one language's meaning; `repr` gives the mechanism and the language fills it (manifest, §language-invariant) |
| **`repr` as it stands** (`packages/core/src/repr/`, its `_spec/README.md`) | the tree core: one node shape, lossless atoms, typed and category columns, a pinned Merkle hash, addresses with forms and a resolver table, languages as data with a units hook, JSON, S-expression and MessagePack codecs with a conformance suite, patches of six ops with inverses, net `Changes`, `diff` and `merge3` with their laws | everything it has: each need extends its model, never a second tree. Its recorded choices that a need questions: the S-expression as "a printing for people, never stored"; a bare word read as a string; a `Uint8Array` as a column; "relative addresses are not read" and "definitions wait"; a revision named by `hashNode` alone | nothing: what it holds stays, and a need that would move the pinned hash is a hash version asked of the authors (manifest, §identity-pinned) |
| **Seq\*'s language and Struct\*'s plugin on `repr`** (`packages/seq/core`, `packages/struct/plugin`) | the composers of `repr` today: a language on the tree with its builder, address forms with resolvers, column params, patches, and specs printed as S-expressions | the checks every change runs: their specs read, print, hash and patch the same after each step; a reader option's default keeps their texts reading as they do | their languages' words and forms. Why: theirs |
| **CBOR** (RFC 8949), its typed arrays (RFC 8746) and the IANA tag registry | a binary encoding with native byte strings, big numbers, half-precision specials and an open space of tags, an unknown tag passed through by a generic decoder | the binary spelling: its major types for atoms, typed-array tags for columns as their bytes lie, tags for what CBOR lacks, a tag range given to the codec | a general CBOR library as a dependency (core has none; MessagePack's encoder and decoder are its own, `data/msgpack`); deterministic encoding as identity (the hash is of the tree, never of bytes) |
| **Lisps' readers and printers** (Common Lisp, Clojure and EDN's tagged literals, rewrite-clj's comment-keeping trees) | S-expression spellings that are stored and diffed, keywords and symbols apart from strings, comments kept by editing tools | symbols as bare words with strings quoted, a tagged literal for what text lacks, comments as data attached to the tree | reader macros and evaluation (nothing evaluates when read) |
| **Composition by definition** (USD's inherits and specializes, CSS custom properties, Nix's attribute overrides, Mol\*'s own state templates) | named reusable subtrees instantiated with arguments and overridden at the place of use | one rule: an override at a use wins over the definition, an outer use's over an inner's; exposed names as the stable surface of a definition | strength orders between competing opinions (one writer per value needs none), computed overrides |

## Needs restated

Each need as `repr`'s own, with where it stands on `master` (**there**, **partly**, **missing**, or **language
layer**: not core's) and the draft that answers it.

### Values

| # | Need | Stands | Draft |
|---|---|---|---|
| R1 | A **symbol** atom: a name (an enumerated value, a compact identifier, a word a language reads as a name) that a schema-free reader keeps apart from a string, in every spelling | missing (a bare word reads as a string) | atoms A1 |
| R2 | A **quantity** atom: a number and a unit as written, hashed as written (`7.1uM` is not `0.0071mM`); what a unit means stays the units hook's | partly (the units hook reads a quantity string in a number slot) | atoms A2 |
| R3 | An **address** atom: an address as a value anywhere (a param, a list, an argument, custom data), kept apart from a string with no language | partly (addresses are strings in `ref` slots; `tree/address.ts` parses them) | atoms A3 |
| R4 | A **bytes** atom: a byte string, apart from a `uint8` column | missing (a `Uint8Array` is a column) | atoms A4 |

### Identity and remarks

| # | Need | Stands | Draft |
|---|---|---|---|
| R5 | **Remarks**: comments and a tool's data on any node, kept through every spelling and every patch, never validated; outside the **meaning hash**, inside a second **remark hash**; a revision that changes only remarks is a revision | missing | remarks M1–M4 |

### Spellings

| # | Need | Stands | Draft |
|---|---|---|---|
| R6 | A **CBOR codec** beside the MessagePack one: the binary spelling, typed columns as typed-array tags, the atoms CBOR lacks as tags of a range the caller names | missing | spellings S1 |
| R7 | The **S-expression as a stored spelling**: printed whole (no elision), comments read as remarks and printed back, one canonical printing | partly (a printing and its reader; columns elided past the head; `;` comments skipped) | spellings S2 |

### Patches

| # | Need | Stands | Draft |
|---|---|---|---|
| R8 | **Change classes** read from a patch: structural, value, rename, reparent, order, remark, each at its address, with the keys and the rows of a value change | partly (net `Changes`: made, params, children, removed, moved) | change-classes C1 |
| R9 | A **`set` on a range of a column**: dense rows or a sparse row list, with its inverse, normalized, validated and classed as a value change of those rows | missing (a `set` writes a whole column) | column-ranges K1 |

### Composition

| # | Need | Stands | Draft |
|---|---|---|---|
| R10 | **Relative addresses**: `./a/b`, `../c`, resolved against the node that holds them, followed by moves | missing ("not read: they belong to definitions") | definitions D2 |
| R11 | **Definitions**: a named subtree with typed parameters and exposed names; a use with arguments and overrides by relative address; one override rule; expansion bounded; integrity by refs | missing ("definitions wait") | definitions D1, D3–D5 |

### Language layer (not core's)

The node model's mapping (a head, arguments and attributes); kernel and namespace versions and must-understand; a
hash's version prefix; history entries, transactions and tags; overlays and overlay documents; activation;
alternatives; a document's front matter (which spelling, which tag range); the units table; the change class of a
resolution.
