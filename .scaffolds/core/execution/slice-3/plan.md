# Plan: slice-3

The loop is [loop.md](loop.md); the items are [checklist.md](checklist.md).

Work id `slice-3`. What a language on the tree needs of `repr` that it does not give, found by a language's design
pass against `repr`'s code and restated as R12–R15 in the [sources](../../sources/README.md): kinds in a dotted
namespace and operator heads on values ([heads](../../design/heads.md)), a definition's records written as a headed
node ([record-kinds](../../design/record-kinds.md)), and edits among siblings with no id (
[child-places](../../design/child-places.md)). The first three block that language's first build lane; the fourth blocks
nothing and follows them. The authors' words: "let's start the subsession that adds the missing features".

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `slice-1` (closed) | values, remarks, spellings, classes, ranges | the four atoms, remarks and two hashes, the CBOR codec, the stored S-expression, `set-rows`, change classes |
| `slice-2` (closed) | definitions | relative addresses, definitions and uses, expansion, exposed names |
| `slice-3` | heads, record kinds, child places | dotted namespaces, operator data forms, record kinds in definitions; then insert, remove and move by index |

## The designs

| Design | Lanes |
|---|---|
| [heads](../../design/heads.md) | HEADS |
| [record-kinds](../../design/record-kinds.md) | RECORDS |
| [child-places](../../design/child-places.md) | PLACES |

## How this work runs

- Slice-2's loop and fold-back as they stand ([loop.md](loop.md)): every merge runs the whole workspace's quick lane;
  proofs shown against their regression; property tests with a medium sweep; independent oracles; the spec in rules
  and reasons, read at every gate by a fresh agent; a gate ticked before the next stage's first item.
- Stage 1 runs HEADS and RECORDS beside each other (their files and sections apart, [loop.md](loop.md)); GATE 1 lands
  the three blocking needs on this branch and they are reported to the language's session then, before PLACES starts.
- `def/expand.ts` stands at 834 lines (`file-size`'s note): RECORDS reads its keys through the one reader and does
  not grow it; a growth past the note splits it along its seams first, no behaviour change.
- PLACES after GATE 1, on its own; cuttable at GATE 1 if the blocking three took the slice.

## Done when

- A kind `a.b:c` reads, prints, hashes, validates and patches in every codec, inside an address as a form's head, and
  as a remark type; its namespace is foreign to a language unless it equals the language's id (codec and address
  conformance cases).
- Each of the twelve operators heads a data form in the tree (a param, a list, args, custom data, a slot) and inside an
  address, read with no language by every codec; one with an id or children refused by every reader; a language
  declaring one checked (conformance cases).
- A language with a record kind writes `parameters`, `with` and `exposes` as nodes of it; validation, expansion, ref
  following, link integrity through uses and re-validation give what the record spelling gives (definitions
  conformance cases in both spellings; the expansion property comparing them).
- `insert`, `remove` and `move` by index under a parent of id-less children apply and invert exactly; `diff` emits them
  (bounded); the classes see the item; `merge3` merges equal child lists and conflicts on others (patch conformance
  cases, diff's and merge's laws with id-less children).
- No stored hash moves (the pinned test unchanged); the Measurements below within budget; every check green.

## Gate 0

Read against the language's needs and its corpus's counts (14 forms with a dotted namespace,
11 with an operator head and 2 fragments not read, 7 fragments writing definition records as headed forms, 208 of 653
parents holding an id-less child).

1. **H1, the namespace grammar**: `namespace = word ("." word)*` before one `:`, the local name one word; namespaces
   compared whole ("mine or foreign"); keys stay ids (a namespaced key quoted). Recommended: as drafted.
2. **H2, the closed list**: `=`, `!=`, `<`, `<=`, `>`, `>=`, `+`, `-`, `*`, `/`, `->`, `?` (the language's corpus
   writes all twelve; `?` and `->` read for any language as a mark and an arrow). Recommended: these twelve; a symbol
   joins by a design. Alternative: add `%` and `^` now (no case writes them).
3. **H2, where operators sit**: data forms only (no id, no children), read with no language by every reader, wherever a
   data form may sit; a language declares those it reads as `data` kinds, an undeclared one `kind.unknown`.
   Recommended: as drafted.
4. **G1, the name and reach**: `DefinitionsSpec.recordKind`, read at `parameters`, `with` and `exposes` only, its params
   typed by the role (the kind declares none). Recommended: as drafted. Alternative names: `groupKind`, `fieldsKind`.
5. **G1, identity**: a record and a record-kind node are two values with two hashes; the instance cache key reads
   arguments by name, so either spelling shares an instance (the cache key is never stored). Recommended: as drafted.
6. **Need 4 in this slice**: R15 blocks nothing. Recommended: build it as stage 2, after GATE 1 lands the three
   blocking needs; cut to `packages/core/TODO.md` at GATE 1 if stage 1 overran.
7. **P1, the ops' shape**: an index place `{ index }` and a `child` target on `remove` and `move`; under a parent with an
   id-less child the index forms only (`after` and address targets stay `unaddressable` there), elsewhere both; a new
   `ClassedChange.child` for an id-less made or removed child. Recommended: as drafted.
8. **P2, `diff`'s bound**: matching id-less children costs O((n+m)·D) (a longest common subsequence by keys).
   Recommended: an internal bound of 10^6 matching steps per parent, past which the parent is replaced as today; no new
   option. Alternative: a `diff` option.
9. **P4, `merge3`**: a parent with an id-less child is one key for its child list (equal lists merge, others conflict
   as `order`). Recommended: as drafted; index transforms a later design.
10. **Branches**: the integration branch is this session's, `claude/core-repr-needs-2-694a35`; lanes in their own
    worktrees `core-<lane>` on `core/<lane>`, merged one at a time. Nothing pushed; the PR's message drafted for the
    authors.

## Measurements

| What | Path and test | Budget |
|---|---|---|
| `hashNode` of a 10^5-node tree | `hash.heavy.test.ts` | within 2 % of the parent |
| the S-expression, JSON, MessagePack and CBOR reads of a 10^5-node tree (a kind checked at every node) | `msgpack.heavy.test.ts`, `cbor.heavy.test.ts`, a heavy row HEADS adds for the text codecs | within 3 % of the parent |
| `expand` of the quick representative with a record kind | `expand.test.ts` (quick) | the representative; equal to the record spelling's within noise |
| `diff` of a 10^5-node tree with no id-less child | `diff.heavy.test.ts` | within 2 % of the parent |
| `diff` of a parent of 10^4 id-less children, one inserted, one removed, one changed | `diff.heavy.test.ts` (PLACES) | linear in the children; four ops out (a changed id-less child is a remove and an insert) |
| an insert by index into a parent of 10^4 children, applied and inverted | `scale.test.ts`'s heavy rows (PLACES) | linear in the children, as an insert by `after` |

## Testing strategy

As slice-2's: each lane's conformance cases in the same commit as its code; a seeded property per mechanism with a
medium sweep at 100× (the expansion property over both record spellings; diff's and merge's laws and the inverse law
over trees with id-less children), each against an independent oracle (a walk of both roots, expansion by substitution,
a list edited by hand); the heavy rows above; the whole workspace's quick and medium lanes at each merge.

## Stages and lanes

### Stage 0: designs

The three drafts agreed at Gate 0 and moved to `design/`; each read by an independent strong agent against `repr`'s
spec and code before its lane starts, its findings settled in the design.

### Stage 1: the blocking needs

- **HEADS** (strong): H1 and H2 in `tree/`, every codec, `schema/check.ts`, `schema/checker.ts`'s namespace reads, the
  patch work's node check; conformance cases; the spec sections the design names.
- **RECORDS** (strong, beside HEADS): G1 in `schema/` (definitions, validation, skeleton, normalization, changes),
  `def/`, `patch/def-refs.ts`; definitions conformance cases in both spellings; the spec sections the design names.
- **Files apart**: HEADS owns `tree/`, `codec/`, `codecs/`, `schema/check.ts`, `patch/work.ts` and the codec and
  address conformance suites; RECORDS owns `schema/definitions.ts`, `schema/validate-defs.ts`, `schema/skeleton.ts`,
  `schema/normalize.ts`, `schema/validate-changes.ts`, `schema/checker.ts`, `def/`, `patch/def-refs.ts` and
  `patch/conformance-defs.ts`. The spec's `schema.md` is shared by section (HEADS: Schema's kinds and Validation;
  RECORDS: Schema › Definitions); a file either needs outside its list goes to the orchestrator first.
- **GATE 1**: the checks; both reviews closed; the spec read against H1, H2, G1 by a fresh agent, fixes as a lane of
  their own; the three needs reported to the language's work with the branch and commits.

### Stage 2: child places

- **PLACES** (strong): P1–P4 in `schema/ops.ts`, `patch/`; conformance cases; the laws' generators; the heavy rows.
- **GATE 2**: as GATE 1, against P1–P4.

### Last stage

The measurements; the spec read whole (SPECREAD); GATE last; FINALIZE (the fold-back, the record, the PR message
drafted).

Re-planned 2026-12-09: Gate 0 agreed, the ten questions as recommended (the authors: "Agree as recommended"): the
twelve operators; `recordKind`; need 4 in this slice as stage 2; `diff`'s bound internal (10^6 matching steps); the
drafts moved to `design/`.

Re-planned 2026-12-09: the designs' independent reviews (child-places 7 must-fix and 5 should-fix; heads and
record-kinds 3 must-fix and 11 should-fix) settled in the designs; the six calls agreed as recommended (the authors:
"Accept all six"): a record-kind node read at every record position of a parameter's type; `any` takes both
spellings, `map` of `any` records only, a node slot the node only; the placed-value counts read the record; an id-less
child moved across parents a removed and a made entry; no `rename` on an id-less child's move; a remark of an id-less
child against a list change, and an id'd child both sides inserted there, an `order` conflict.

Re-planned 2026-12-09: three later needs sent by the language's work (R16 the S-expression reader's throughput, R17
CBOR columns aligned, R18 no empty list left by a patch), placed by the authors ("R18 in PLACES; R16-17 stage 3"):
R18 built inside PLACES; R16 and R17 a stage 3 after GATE 2, their designs drafted for the authors' agreement before
their lanes.

Re-planned 2026-12-09: stage 3's designs agreed as drafted (the authors: "Agree both"): column-alignment (R17, lane
ALIGN) and reader-throughput (R16, lane THROUGHPUT), each reviewed independently before its lane, the two lanes beside
each other (CBOR and the S-expression reader apart), after GATE 2.

Re-planned 2026-12-09: stage 3's designs revised by their independent review (6e6bf1b68); the padding mechanism the
review proposed agreed (the authors: "Nested 55799 tags"): CBOR's self-describe tag nested 0 to 7 times, no tag of the
block spent. MessagePack's columns, unaligned the same way, to `packages/core/TODO.md`.

Re-planned 2026-12-09: PLACES's two design amendments agreed (the authors: "Accept both"): child-places P4, remark-only
edits of an id-less list merge per child when neither side changed the list; heads H2, an insert by index takes an
operator node with no id and no children.

Re-planned 2026-12-09: R19 (a range reader's validators, from the Meso* reading layer) placed in slice-3 as a small
lane (the authors: "Small lane in slice-3"); [range-validators](../../design/range-validators.md) V1 agreed ("Agree
V1"); lane VALIDATORS after SPECREAD and PERF, before the last gate.

