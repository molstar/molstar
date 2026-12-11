# Plan: slice-1

The loop is [loop.md](loop.md); the items are [checklist.md](checklist.md); the current state is [state.md](state.md).

Work id `slice-1`. What `repr` gains so that a language on the tree can keep names, measured values, links and payloads
apart from text with no language at hand; carry comments and a tool's data outside its meaning; store a document in a
binary spelling with open tags and in a text spelling people write; tell a holder what kind of change a patch made;
and write a few rows of a large column. Each need is restated from the [sources](../../sources/README.md) as `repr`'s own
drafted and agreed into [design/](../../design/README.md): five build here, the sixth (definitions and relative addresses) is drafted
here and built in slice-2. Planned now, beside a language's design; built after the authors' Gate 0, when a language
on the tree starts building on it.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `slice-1` | values, remarks, spellings, classes, ranges | the scaffold and six drafts (Gate 0); then the four atoms, remarks and two hashes, the CBOR codec, the stored S-expression, `set-rows`, change classes |
| `slice-2` | definitions | relative addresses, definitions and uses, expansion, exposed names; planned at slice-1's close from its Provisional draft |

## The designs

| Design | Lanes |
|---|---|
| [atoms](../../design/atoms.md) | ATOMS |
| [remarks](../../design/remarks.md) | REMARKS |
| [spellings](../../design/spellings.md) | CBOR, STORED |
| [change-classes](../../design/change-classes.md) | CLASSES |
| [column-ranges](../../design/column-ranges.md) | ROWS |
| [definitions](../../design/definitions.md) | (slice-2) |

## How this work runs

- Drafts in `drafts/`, agreed into `design/<topic>.md` at Gate 0; written in `repr`'s own terms, citing no project read
  as input (manifest, §core-own-terms, §language-invariant).
- Gate 0 in one step: the authors read the scaffold, the sources and the drafts' text. Nothing is drawn, so no mock;
  each lane compiles its draft's types first, as its first commit.
- Every lane keeps the pinned hash (manifest, §identity-pinned) and adds its cases to the codec or patch conformance
  suite in the same change.
- `repr`'s composers move in the lane that changes what they read: Seq\* (`packages/seq/*`), Struct\*'s plugin,
  `@molstar/io`, `cli/seq-render`.

## Done when

- The five drafts are agreed into `design/`, their decisions written into `packages/core/src/repr/_spec/README.md`
  (each design's `## In the specs` rows resolving; `designs-in-specs` green with none pending).
- The four atoms, remarks with `hashRemarks` and `revisionOf`, the `remark` op, `CborCodec`, the stored printing,
  `set-rows` and `classifyChanges` exist, each with its conformance cases passing in every codec and the patch suite,
  and the pinned hash test unchanged.
- The Measurements rows within budget; the composers' tests green; the checks green.
- slice-2's plan drafted from the definitions draft and the authors' word.

## Gate 0

Asked of the authors, each with a recommendation. The answers, with the authors' words, go into the drafts as they
move to `design/` and into this plan's dated lines.

1. **The scaffold and the sources**: `.scaffolds/core` as written, for all of `@molstar/core` with `repr` its first
   work; the sources table and the eleven needs as restated? (Recommended: yes.)
2. **The slicing**: slice-1 builds atoms, remarks, spellings, change classes and column ranges; slice-2 builds
   relative addresses and definitions, whose draft is Provisional (its direction asked now, its details settled by
   slice-2's plan against a language's cases)? (Recommended: yes; definitions are the largest design and stand on the
   address atom and stored patches.)
3. **`repr`'s public API**: `@molstar/core/repr` is new in v6 (no v5 counterpart) and never released, so a change to it
   is no break: nothing goes into `.v6/plans/breaking-v6-changes.md`, no shim is kept, and the composers (Seq\*,
   Struct\*'s plugin, `@molstar/io`, `cli/seq-render`) move in the same lane; a user-facing addition gets its
   `.v6/changelogs/` entry? (Recommended: yes, as for `@molstar/ui`, Struct\* and Seq\*.)
4. **Refs become address atoms** ([atoms](../../design/atoms.md), A3): normalization turns an address string in a `ref`
   slot into an address atom, which moves once the hash of every normalized tree that holds a ref; and an address
   atom anywhere (`custom`, `any`, a list) is a ref that follows moves, a string never? (Recommended: yes: one rule a
   tool with no language can follow. The alternative keeps refs as strings in typed slots, no hash moves, and two
   kinds of address forever.)
5. **The text dialects** (atoms, A5): bare words stay strings by default (`strings`); a reader asks for `typed`
   (bare words symbols, `7.1uM` a quantity, strings quoted)? (Recommended: yes: every text written today reads the
   same; `94A` would read as a quantity under `typed`.)
6. **Atoms in memory** (atoms, A6): frozen objects of private classes, symbols interned, bytes a wrapper apart from
   the `uint8` column; no `$` key in the in-memory tree? (Recommended: yes.)
7. **Remarks** ([remarks](../../design/remarks.md)): a node field with anchors (`head`, `tail`, a key, an argument), not
   children of a reserved kind; the meaning hash is today's `hashNode`, unchanged; a revision is named by both hashes
   (`revisionOf`), which is today's name for a tree with no remark? (Recommended: yes: no walker of children changes,
   and no stored hash or revision name moves.)
8. **CBOR** ([spellings](../../design/spellings.md), S1): its own encoder and decoder in `data/cbor`, no dependency;
   RFC 8746 typed-array tags and CBOR's bignums where they exist; a block of eight tags for the rest, given by
   `tagBase`, its default a first-come first-served block registered once the shapes hold; unknown tags refused in
   this slice? (Recommended: yes. Alternatives: register the block now; pass unknown tags through as a value now.)
9. **The stored S-expression** (spellings, S2): one codec, two printings; the stored one prints every column whole and
   keeps comments as remarks; the spec's "a printing for people, never stored" is rewritten? (Recommended: yes.)
10. **Change classes** ([change-classes](../../design/change-classes.md)): six classes (seven after the review: `relink`) read from net `Changes` (which gains
    `reordered`, `rewritten`, `rows`, `remarks`); a ref rewrite classed `rename`; `KindSpec.ordered` turns `order`
    into `structural`; a resolution's class stays the holder's? (Recommended: yes.)
11. **Column ranges** ([column-ranges](../../design/column-ranges.md)): `set-rows`, copied once a column a patch; the column
    hash stays whole (a chunked column hash is a hash version, carried); `diff` and `merge3` unchanged for columns?
    (Recommended: yes; the chunked hash when a holder streams writes at frame rate, measured first.)
12. **A pointer in the package**: `packages/core` has no `AGENTS.md`; the method puts the scaffold's pointer in the
    governed package's. Add a short `packages/core/AGENTS.md` (what core is, its specs, the pointer) in ATOMS's lane?
    (Recommended: yes; until then the root table is the only pointer.)
13. **Gates without mocks**: Gate 0 in one step (text); each stage's gate a review of the merged lanes against their
    designs, the conformance suites and the Measurements; no novice pass (nothing drawn)? (Recommended: yes.)

## Testing strategy

- **Every lane**: its draft's types compiled first (a type test, `@ts-expect-error` for misuse); its cases in
  `codec/conformance.ts` or `patch/conformance.ts`; the pinned hash test untouched; a seeded property test for what it
  adds (round trips by both hashes, inverses, classes against a walking oracle); the issue catalog test.
- **Codecs**: the conformance suite whole for JSON, S-expression (both dialects, both printings), MessagePack and
  CBOR; a seeded fuzz of the CBOR reader (never a throw); a float printing sweep for the stored S-expression.
- **Composers**: `pnpm test:unit packages/core packages/seq packages/struct packages/io cli/seq-render` at every merge;
  `pnpm test:medium` where a lane touches what it covers.
- **Lanes**: quick representatives (small fixtures) in the quick lane; throughput, scaling and wall-clock bounds in
  the heavy lane (`itWithin`).

## Stages and lanes

### Stage 0: designs

The scaffold, the sources, the six drafts (written); an independent review of the drafts against `repr`'s spec and
code by a fresh agent, its findings fixed in the drafts; Gate 0.

### Stage 1: values and identity

- **ATOMS** (`briefs/atoms.md`, strong): the four atoms, their classes and constructors; hash prefixes and a pinned
  hash each; the dialects in `atoms.ts`, the address reader and the S-expression codec; JSON's `$sym`, `$q`, `$addr`,
  `$bytes`, MessagePack's `0x1b`–`0x1e` and `bin`; `symbol`, `quantity`, `bytes` param types and their normalization;
  `ref` normalized to an address atom and refs read anywhere; the builder's types; the composers moved;
  `packages/core/AGENTS.md` (Gate 0, Q12).
- **REMARKS** (`briefs/remarks.md`, strong, after ATOMS: the same files): `Node.remarks`, anchors, `hashRemarks`,
  `revisionOf` and the patch's `base`/`result` by it; the `remark` op and its inverse; `Changes.remarks`; `diff` and
  `merge3` over remarks; remarks in JSON, MessagePack and the S-expression's people's printing.
- **GATE 1**: the review of both lanes, the conformance suites, the pinned hash, the hash and diff rows.

### Stage 2: spellings and patches

- **CBOR** (`briefs/cbor.md`, strong): `data/cbor` and `repr/codecs/cbor`, the package's exports and the inventory's
  entries (the orchestrator's hot files), the tag block checked free, the heavy throughput test.
- **STORED** (`briefs/stored.md`, strong): the stored printing, comments as remarks, the float printing, `language`
  ordering; the spec's Codecs section rewritten.
- **ROWS** (`briefs/rows.md`, strong): `set-rows`, its refusals, inverse, patch tree, copy once a patch,
  `ParamChange.rows`; the heavy row.
- **CLASSES** (`briefs/classes.md`, strong, after ROWS: the patch's draft and `Changes`): `Changes.reordered` and
  `rewritten`, `classifyChanges`, `KindSpec.ordered`, the oracle property test.
- **GATE 2**: the review of the four lanes, the suites, the Measurements.

### Last stage: measure, finalize

The measurements at full size against their budgets; the spec read whole against the five designs (`designs-in-specs`
with none pending); Finalize (the loop's), slice-2's plan drafted from the definitions draft.

## Measurements

| What | Path and test | Budget | Stage |
|---|---|---|---|
| `hashNode`, a 10^5-node tree with none of the four atoms | `hash.heavy.test.ts` (ATOMS writes it, its parent measured first) | within 2 % of the parent | 1 |
| the ref index build, `scale.test.ts`'s spec | `pnpm test:heavy packages/core/src/repr/patch` | within 10 % of the parent with no atom in `custom` | 1 |
| `diff` of two 10^5-node revisions with no remark | `diff.heavy.test.ts` (REMARKS writes it, its parent measured first) | within 5 % of the parent | 1 |
| MessagePack decode | `msgpack.heavy.test.ts` | unchanged: columns ≥ 200 MB/s, node-heavy ≥ 20 MB/s | 1 |
| CBOR decode | `cbor.heavy.test.ts` (CBOR writes it) | columns ≥ 200 MB/s, node-heavy ≥ 20 MB/s | 2 |
| `set-rows`, 1,000 rows into a 10^7-row float32 column, without hashing | `rows.heavy.test.ts` (ROWS writes it) | under 20 ms, dense and sparse | 2 |
| `classifyChanges`, `scale.test.ts`'s 10 renames and 10 reorders | `classes.test.ts` (CLASSES) | under 0.1 ms | 2 |

Bundle size: not budgeted; core has no size command, and the entries `repr` gains are only loaded by their importers.

## Order and parallelism

ATOMS, then REMARKS (both in `tree/node.ts`, `tree/hash.ts`, the codecs). Then CBOR, STORED and ROWS at once (their own
files: `data/cbor` and `codecs/cbor`; `codecs/sexpr`; `patch/`), each editing its own section of the spec; then CLASSES
after ROWS (`patch/work.ts`, `schema/changes.ts`). Two lanes at once at most, never two in one file.

## Hot files (the orchestrator's only)

`packages/core/package.json` (exports), `scripts/workspace/inventory.json`, `pnpm-lock.yaml`, `.v6/changelogs/`, the
codec and patch conformance suites' case lists when two lanes add to one at once, this work folder.

## Known risks

- **Hashes that move**: Q4's ref normalization moves the hash of every normalized tree with a ref, once; any composer
  that stores hashes (a fixture, a cache key in a test) is listed in ATOMS's brief and updated in the lane.
- **Widened values in composers**: every exhaustive branch over a value's type in Seq\* and Struct\*'s plugin gains
  four atoms; the type checker finds them, the composers' tests prove them.
- **Dropped fields**: a path that rebuilds a node field by field drops `remarks`; REMARKS's property test runs every
  codec and op.
- **Column hashing at frame rate**: `set-rows` makes writes cheap and hashes stay whole; carried (Q11).
- **Module size**: `tree/address.ts` (900 lines) and `patch/refs.ts` (814) are past the 800-line note; ATOMS and
  slice-2's relative addresses grow both. A lane that takes either past 1,000 splits it first, as a pure move.
- **Interop**: a foreign CBOR encoder's choices are read or reported, never misread (the CBOR fuzz and fixtures).

## Out of scope

Relative addresses and definitions (slice-2); a chunked column hash; unknown CBOR tags passed through; `diff` inferring
moves and renames; a row-wise merge of columns; anything of a language's layer (its node model's mapping, its
kernel, namespaces and versions, its hash prefix, history entries and transactions, overlays, activation,
alternatives, a document's header).

## Briefs to write

`atoms`, `remarks` after Gate 0; `cbor`, `stored`, `rows`, `classes` after Gate 1.

Re-planned 2026-12-08: Gate 0 agreed: questions 1–13 as recommended (the authors: "agree the rest as recommended"); the six drafts moved to `design/` (definitions Provisional, built in slice-2) their spec rows naming sections that exist, so none is pending; `repr`'s API changes are no break (Q3); the drafts' independent review runs before ATOMS, against the agreed designs.

Re-planned 2026-12-08: the designs' review (25 findings, fixed in the designs): the `set-rows` row of Measurements is budgeted with its hash and compare ("no more than one copy, one hash and one compare of the column", measured at ROWS's start), not "under 20 ms without hashing", which `applyPatch` cannot do; change classes are seven (`relink` added), pending the authors' word with three other refinements (remarks on any node, comments read by the stored codec only, the `set-rows` budget).

Re-planned 2026-12-08: the review's four refinements agreed (the authors: "Agree all four"): the seventh change class `relink`; remarks on any node, the `remark` op with a `path`; `;` comments read as remarks by the stored S-expression codec only; `set-rows` budgeted with its whole-column hash and compare, the chunked hash decided on ROWS's measurement.

Re-planned 2026-12-08: built now, not when a language starts (the authors: "Build it now"); ATOMS split in two lanes one after the other, ATOMS (the values, A1, A2, A4–A6) then REFS (A3: refs as address atoms, Seq\*'s sites), so each is reviewable alone; the integration branch `core/scaffold` is made from this scaffold's branch head.

Re-planned 2026-12-08: GATE 1 passed with `hashNode` at +2.4 % of its parent (medians +3–5 %) against a 2 % budget, accepted as it is, no perf lane (the authors: "Accept, go on"); stage 2 starts with CBOR part 2 and ROWS at once (ROWS leads to CLASSES), STORED after the first of them merges.
