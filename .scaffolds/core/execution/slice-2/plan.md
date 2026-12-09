# Plan: slice-2

The loop is [loop.md](loop.md); the items are [checklist.md](checklist.md).

Work id `slice-2`. Definitions: a subtree written once and used by name, with typed parameters, exposed names,
overrides by relative address and a bounded expansion, from the Provisional design
[definitions](../../design/definitions.md). Drafted at slice-1's close (2026-12-08); its details are settled at its Gate
0 against a language's cases, and it is built when a language on the tree starts building on it.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `slice-1` (closed) | values, remarks, spellings, classes, ranges | the four atoms, remarks and two hashes, the CBOR codec, the stored S-expression, `set-rows`, change classes |
| `slice-2` | definitions | relative addresses, definitions and uses, expansion, exposed names |

## The designs

| Design | Lanes |
|---|---|
| [definitions](../../design/definitions.md) | RELATIVE (D2, D7), DEFS-SCHEMA (D1, D3, D5's surface and exposed names), DEFS-INTEGRITY (D5's override language, integrity and re-validation), EXPAND (D4, D6) |
| (none: a split) | SPLIT, SPLIT-V |

## How this work runs

- Slice-1's fold-back applied in [loop.md](loop.md): every merge runs the whole workspace's quick lane; proofs shown
  against their regression; property tests with a medium sweep; independent oracles; the spec in rules and reasons;
  the spec read at every gate; the spec's Tests section the orchestrator's; lanes' own logs.
- The design is Provisional: Gate 0 settles D3's parameter form, D4's bounds and cache key, D5's exposure rule, each
  against a language's written cases, and moves the design out of Provisional.
- SPLIT first (the authors, 2026-12-08: "split refs.ts under 800 lines during slice-2"): `patch/refs.ts` (983
  lines) split along its seams with no behaviour change, the tests unchanged the proof, before RELATIVE reads it.
- Then RELATIVE (the address grammar and atoms every later lane reads), then DEFS-SCHEMA, then DEFS-INTEGRITY,
  then EXPAND, one after another: each builds on the one before.

## Done when

- A relative address reads, prints canonically, resolves against its holder, and follows moves (address and patch
  conformance cases; the ref index and link integrity read it).
- A def and a use validate by their parameters and exposed names; removing a def in use is refused, renaming it
  rewrites its uses (patch conformance cases).
- `expand` gives the derived tree with overrides applied inner to outer, bounded by depth and nodes, cycles refused,
  instances shared by their inputs' hashes (a seeded property test against an oracle that expands by substitution).
- Change classes stay read from `Changes` alone; `usesOf` gives a def's uses transitively, to which a holder maps an
  edit inside the def.
- `patch/refs.ts` split, every file of `repr` under 800 lines (`file-size` with no note).
- The Measurements below within budget.

## Gate 0

Read against the first language that writes definitions (the modelling language on the tree; its cases in the
[sources](../../sources/README.md) in words). Ten cases, by shape: node defs of 1 to 8 nodes used once or twice, one
two-def chain, one def exposing two of three children, one library template with a ref parameter, kinds with a
fallback body, expression templates and named expressions (the language's, evaluated), override lists with no def (the
language's stored patches). None writes `../`, a `def` passed as an argument, or a ref from a body to its own nodes.

1. **D3, a parameter inside a body**: `(<arg> <name>)`, a data form of the kind the language names, in typed slots.
   Recommended: keep it; a default lives only in the parameter's declaration (a language lowers a default written at a
   hole into it); a use's arguments a record by name (a language maps positional spellings). Cut the `def` parameter
   type to a later slice: no case writes one.
2. **D4, the cache key**: the design keys an instance by the def's meaning hash, which does not move when an inner def
   of a chain changes. Recommended: the def's expanded hash (bottom-up, itself cached), the arguments' hashes (a ref
   argument by its address, as every ref), the overrides' hash; drop the resolved targets of outward relative refs (no
   case; an instance keeping refs as written is independent of where it sits).
3. **D4, the bounds**: `maxDepth` 32 (realistic nesting 3 to 4) and `maxNodes`, counted as the distinct nodes expansion
   makes (an instance shared by N uses counts once), options of each `expand` call and a default a language sets
   (`Language.definitions`), never a codec's. Past either, issues, never a truncation. Recommended default `maxNodes`:
   10^6, ten times a realistic document (10^5 nodes; per-copy data is columns, never uses). Alternative: 10^7.
4. **D5, the exposure rule**: requiring an exposed name for every override would force the plainest defs to expose
   their whole body. Recommended: the instance root's own params and children are always its surface (overridable, as
   a kind's params); a descendant only through `exposes`, a record from a name to a relative address (a list of ids as
   shorthand), so a rename inside the body rewrites the map and uses keep the name; `(exposed <name>)` resolves on a
   use or on a node holding one use in a slot; removing an exposed name a use or a ref reaches is refused as a dangling
   ref; a use's `set` is a stored patch of any op (a host adds children to its instance).
5. **D1, the body**: every written def is one node with its own kind and params; the design makes the body the def's
   children under the use's kind. Recommended: a def holds one body root; the instance is that root (its kind, params,
   children) with the use's id at the use's place; validation reads a use as its def root's kind, so a use fits a
   kind-typed slot or a parent rule.
6. **Defs outside the tree**: a library's template, found by address outside the document. Recommended: `expand` takes
   a def resolver (an address to a def and its hash); the hash enters the cache key.
7. **A kind with a fallback body**: a kind's declaration naming a def as its body, expanded only when a reader without
   the kind's implementation asks. Recommended: a followup (`packages/core/TODO.md`), built when a language asks;
   question 6's resolver is the hook it would use.
8. **D2, relative addresses**: overrides and exposed names need `.` and `./a/b`; no case writes `../` or `/*`.
   Recommended: build the whole grammar (R10 asks for it; its cost is small), the unwritten parts proved by core's own
   conformance cases.
9. **Plainness by place** (carried from slice-1): with `expand` sharing one instance among N uses, printing by object
   identity would depend on how a tree was built. Recommended: decide plainness by place in JSON and the S-expression
   (the codecs that take a language; MessagePack and CBOR always tag), on the walk the declared-order printer already
   makes; pin the codecs' conformance cases.
10. **Out of `repr`**: a block repeated per child of an argument (computation), recursive named expressions
    (evaluated), override lists over a subtree with form steps: the language's. Recommended: recorded, no mechanism.

## Measurements

| What | Path and test | Budget |
|---|---|---|
| `hashNode` of a 10^5-node tree with no definitions | `hash.heavy.test.ts` | within 2 % of the parent |
| the ref index build with relative refs, `scale.test.ts`'s spec | `scale.test.ts` | within 10 % of the parent with none |
| `expand` of 1,000 uses of 10 defs, 100 nodes each (a ceiling: realistic is tens of uses) | `expand.heavy.test.ts` (EXPAND) | linear in distinct instances; measured at EXPAND's start |
| `expand` of 50 uses of 5 defs of 8 nodes, nesting 3, a chain and a root-param override | `expand.test.ts` (quick) | the representative |
| an edit of an inner def of a chain | `expand.heavy.test.ts` | re-expands only the uses that reach it |
| a one-key override edit re-expanding one instance | `expand.heavy.test.ts` | the changed instance rebuilt, the written tree walked once |

## Testing strategy

As slice-1's, with its fold-back: each lane's conformance cases, a seeded property test per mechanism with its medium
sweep and an independent oracle, the heavy rows above, and the whole workspace's quick and medium lanes at each
merge.

Re-planned 2026-12-08: Gate 0 agreed: the ten questions as recommended, `maxNodes` 10^7 (the authors: "Agree, maxNodes
10^7"); the design revised by them and moved out of Provisional before its independent review.

Re-planned 2026-12-08: the design's independent review (8 must-fix, 14 should-fix); the authors' eleven calls agreed as
recommended ("Agree all eleven"): an override patch language relative to the instance (an applied op never targets a
form); relative addresses based on their holder, `exposes` on the body root, the body root's id required; no ref
leaving a body and no relative `def` in this slice; `maxNodes` counts placed nodes (10^7, computed without building)
and a derived depth past `MaxDepth` refused; the expanded hash a cache key only, never stored or pinned; a use's `set`
one key to merge and diff; the incremental budget relaxed (changed instances rebuilt, the written tree walked once); the
def resolver in validation and patching; the language names `(exposed …)`; no list shorthand for `exposes`; a
caller-held cache checked against the call's bounds, keyed by language, two generations. `schema/validate.ts` split
before DEFS.

Re-planned 2026-12-08: the revision's five open points settled by the orchestrator as recommended (implementation
detail inside the agreed design): `exposes` read by its role on a body root, never declared by every kind; the
instance skeleton in `schema` while its dry run is over ids; an exposed step ends an override's address; an unresolved
use a warning; `atoms.md`'s stored-patch line names the override language. The fallback body and the memo in
`packages/core/TODO.md`.

Re-planned 2026-12-08: the design's re-review (N1–N3 must-fix, S1–S15) settled by the orchestrator inside the agreed
rules and applied (768399494); DEFS split in DEFS-SCHEMA and DEFS-INTEGRITY. The revision's four invented rules
confirmed: a relative `at` in a stored patch `repr.patch.op`; `Expansion.exposed` keyed by the ref's canonical text; no
relative ref in content without an address (the slot-holder rule dropped); `usesOf` gives a slot-held use by its
holder's address. RELATIVE starts beside the design's last check: D2 and D7 were not reopened by it.

Re-planned 2026-12-08: RELATIVE's four names the design did not give (`parseAddress`'s `relative` option and
`ParseAddressOptions`, `printPattern`, `isRelativeWord`) and its ref index build with relative refs at +13–16 % of the
parent's with absolute refs (budget 10 %) accepted (the authors: "Accept them"); written into definitions D2 and D7.
