# Sources

What the core work is drawn from (§sources). Each source says what it is, what we take, what we leave and why.
Sources point at the designs, never the other way (§self-contained); the designs restate every idea taken as `repr`'s
own need, in its own words (manifest, §core-own-terms). The drafts named here were agreed at slice-1's Gate 0
(2026-12-08); each is a design in [design/](../design/README.md).

## The table

| Source | What it is | What we take | What we leave, and why |
|---|---|---|---|
| **A modelling language on the tree** (read as input, never cited) | a language of expressions written on `repr`: a spec is data an engine evaluates, spelled in three interchangeable spellings with equal hashes, extended by declarations that are themselves data, edited only by patches whose kind of change an engine reads to rebuild the least | the mechanisms, restated in [Needs](#needs-restated): atoms a schema-free reader keeps apart from strings (a symbol, a quantity as written, an address, bytes); remarks kept in every spelling and outside the hash of meaning, with a second hash over them; a binary spelling whose tags are open; the S-expression stored, with its comments; the kind of each change read from a patch; a `set` on a range of a column; addresses relative to a node; definitions with typed parameters, exposed names and overrides; and from its later design pass, read against `repr`'s code: kinds named in a hierarchical namespace, operator heads on values, a definition's records written as headed forms, edits among unnamed siblings | its language layer: its node model (a head, arguments and attributes, an id as a first argument) and the mapping to `repr`'s node; its kernel, namespaces, versions and must-understand rule; its hash's version prefix; its history entries, transactions and tags; its overlays and overlay documents; activation and alternatives; its front matter; its units table; the change class of a resolution (outside the tree). Why: one language's meaning; `repr` gives the mechanism and the language fills it (manifest, §language-invariant) |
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
| R10 | **Relative addresses**: `./a/b`, `../c`, resolved against the node that holds them, followed by moves | built in slice-2 | definitions D2 (grammar, one base, atoms, resolution, moves, refs inside a body), D7 (relative text in the spellings) |
| R11 | **Definitions**: a named subtree with typed parameters and exposed names; a use with arguments and overrides by relative address; one override rule; expansion bounded; integrity by refs | built in slice-2 | definitions D1 (a def and a use), D3 (parameters), D4 (expansion, the def resolver), D5 (overrides, the surface, exposed names, integrity), D7 (the hole as a data form); D6 (plainness by place) follows from D4's sharing |

### Heads (slice-3)

| # | Need | Stands | Draft |
|---|---|---|---|
| R12 | **A kind's namespace is a dotted name** (`a.b:c`): a language whose namespaces are hierarchical names its kinds by them, in every spelling | missing (`KindPattern` takes one word before the `:`; the readers refuse such a kind, the printers throw) | heads H1 |
| R13 | **Operator words as kinds of data forms**, in the tree as inside an address: a closed list (comparisons, arithmetic, an arrow, a mark) a language may declare; never a node with an id or children | partly (the six comparisons head a form inside an address only; a node with one as its kind is refused) | heads H2 |

### Definitions, read (slice-3)

| # | Need | Stands | Draft |
|---|---|---|---|
| R14 | **A definition's records written as a headed node**: where a language has no bare record, `parameters`, `with` and `exposes` hold a node of one kind with params only, read as the record of its params by every pass | missing (`checkLanguage` asks for untyped records; validation, the skeleton, expansion and integrity read records) | record-kinds G1 |

### Patches among unnamed siblings (slice-3, after the blocking three)

| # | Need | Stands | Draft |
|---|---|---|---|
| R15 | **`insert`, `remove` and `move` among siblings where some have no id**: a place an inverse restores; `diff`, the classes and `merge3` seeing one item | missing (`repr.patch.unaddressable`; `diff` replaces the parent) | child-places P1–P4 |

### Spellings, later (slice-3, after the blocking three; placement the authors')

| # | Need | Stands | Draft |
|---|---|---|---|
| R16 | **The S-expression reader's throughput**: `readForms` in the `typed` dialect reads 18 to 19.5 MB/s on a 10^5-node spec of three params a node (6.45 MB), so a language wanting 20 MB/s or more for its text spelling is bound by the reader alone; profiled and sped up (tokens, the word rule, numbers and quantities, allocation per form), with a heavy-lane benchmark | built in slice-3 (THROUGHPUT) | reader-throughput |
| R18 | **A patch leaves no empty list behind**: a `remove` of a parent's last child leaves `children: []`, so remove-then-insert-then-remove gives a tree equal by hash but not by structure; an emptied `children` (and `remarks`) dropped by the patch, as an emptied `params` is | built in slice-3 (PLACES) | child-places (R18 rows) |
| R17 | **CBOR columns aligned**: the writer pads before a typed column's payload so every column decodes as a typed-array view (zero copy), never by chance of its offset; a test holds that a written column always decodes as a view | built in slice-3 (ALIGN) | column-alignment |
| R19 | **A range reader's validators exposed**: `AssetRangeReader` gives the first response's `ETag` and `Last-Modified` (absent where the source has none: a file, a `Blob`), so a reader pinned by validators, re-opening the asset later, detects it changed and not only its size (from the Meso* reading layer, 2026-12-09; non-blocking; `util/assets-range`, outside `repr`) | partly (a change between one reader's pages is refused `AssetRangeError`; the validators are read and not exposed) | range-validators (slice-3, VALIDATORS) |

### The cases

The first language that writes definitions, read at slice-2's Gate 0: ten cases, in words, by shape and count, each
with the design's section that answers it or why it stays the language's.

| # | Case | Answered by |
|---|---|---|
| C1 | a node def of 4 nodes, used twice, one use overriding a root param | D1, D3, D5 (the root's params are the surface) |
| C2 | a two-def chain: 2 hosts name the outer def as their base, adding params and children, one overriding the inner def's param | D1 (a body root that is a use), D4 (inner first, the expanded hash, the override patch language), D5 (a `set` of any op) |
| C3 | a def of a root and 3 children, each child with a ref outside the def; 2 children exposed; 2 uses; 1 override on an exposed child; 1 ref from outside into an exposed child through its host | D2 (outside refs absolute; relative ones stay inside a body), D4 and D5 (`exposes` on the body root, the exposed step through a slot, name sites, the derived tree's exposed table) |
| C4 | an 8-node def with no params, used once as a positional child | D1, D4 |
| C5 | a library template with 1 ref parameter, used once | D3 (a ref parameter, keyed by its absolute address), D1 and D4 (the def resolver in validation, patching and expansion) |
| C6 | 4 kinds with a fallback body: 1 node with 1 to 3 holes naming the host's params | a followup (Consequences), the def resolver its hook |
| C7 | 6 expression templates, 2 to 4 deep, with 1 or 2 params, 1 with a default written at a hole | D3 (a default in the declaration, lowered by the language) |
| C8 | 4 named expressions with no parameters | D1, D4 (a def with no params) |
| C9 | 2 recursive named expressions, evaluated | the language's (Rejected alternatives: evaluation) |
| C10 | an override list with no def: a choice of 2 cases, each of 3 `set`s by absolute address with form steps | the language's (Rejected alternatives: an applied op never targets a form) |

None writes `../`, a def passed as an argument, or a ref from a body to its own nodes.

### Language layer (not core's)

The node model's mapping (a head, arguments and attributes); kernel and namespace versions and must-understand; a
hash's version prefix; history entries, transactions and tags; overlays and overlay documents; activation;
alternatives; a document's front matter (which spelling, which tag range); the units table; the change class of a
resolution.

### Outside `repr`

General routines other packages write for themselves, and what a download says when it fails. Line numbers are `master` at `81016e152`.

| # | Need | Evidence | Stands | Work |
|---|---|---|---|---|
| C3 | **A keyed, stateless uniform beside `PCG`, and a unit quaternion from keyed draws**: the draw of a key is the same whatever was drawn before it, so a placement edited in part keeps the rest. | `data/util/hash-functions.ts:597` (`pcgHash`), `:609` (`PCG`: each draw depends on the ones before); `math/linear-algebra/3d/quat.ts` has no random rotation | missing | `slice-6` |
| C4 | **A uniform grid of spheres that takes inserts** (`add`, `overlaps` with a gap) on typed arrays. | `math/geometry/lookup3d/grid.ts:298` (`build`): `GridLookup3D` is built once from all positions | missing | `slice-6` |
| C5 | **A polyline simplified to a tolerance and resampled by arc length**, in 2D and 3D. | none in `math/geometry` | missing | `slice-6` |
| C6 | **A ray against a triangle mesh**, the nearest hit and its normal, with a lookup for a large mesh. | `math/geometry/primitives/ray3d.ts:71–136`: spheres and boxes only | missing | `slice-6` |
| C7 | **A ray marched on a sampled signed-distance grid**: the first zero crossing and the gradient there. | none in `math/geometry` | missing | `slice-6` |
| C8 | **A download no server answered fails by a named error**, as one answered with a failure does. | `util/data-source.ts:68` (`HttpStatusError`); a rejected `fetch` (`:327–329`) keeps the engine's `TypeError`, told apart by its text alone | partly | `slice-6` |
| C9 | **A range reader opened with validators to expect, and a size known without reading a page.** | `util/internal/range-pages.ts:394`: the first page is the probe; the validators are said after the open (`util/assets-range.ts:32`), not asked for | partly | none yet: designed with a cache that keeps ranges |
| C10 | **Sources of an asset composed** (the first that answers, a mirror, an alias, a recorded and a counted one) over `AssetManager`. | none in `util/assets.ts` | missing | none yet: its shape is open |
| C11 | **A key heard pressed is heard let go wherever it is let go**: a keyup for a key the input observer holds down reaches `keyUp` from any target, and every held key is let go on the window's blur. A key pressed on the page and let go in a field that took the focus meanwhile (a search box opened by a shortcut, its first letters typed at once) stays down for the trackball, whose move then runs on: 4.5 nm a second for 20 s and more, until the canvas is empty. | `util/input/input-observer.ts:651–661` (`handleKeyUp`: `getKeyOnElement` and `isInside`, as a keydown); `:590` (`handleBlur` lets the modifiers go, not the keys) | missing | `slice-7` |
