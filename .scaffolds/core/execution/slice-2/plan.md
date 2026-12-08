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
| [definitions](../../design/definitions.md) | RELATIVE (D2), DEFS (D1, D3, D5), EXPAND (D4) |
| (none: a split) | SPLIT |

## How this work runs

- Slice-1's fold-back applied in [loop.md](loop.md): every merge runs the whole workspace's quick lane; proofs shown
  against their regression; property tests with a medium sweep; independent oracles; the spec in rules and reasons;
  the spec read at every gate; the spec's Tests section the orchestrator's; lanes' own logs.
- The design is Provisional: Gate 0 settles D3's parameter form, D4's bounds and cache key, D5's exposure rule, each
  against a language's written cases, and moves the design out of Provisional.
- SPLIT first (the authors, 2026-12-08: "split refs.ts under 800 lines during slice-2"): `patch/refs.ts` (983
  lines) split along its seams with no behaviour change, the tests unchanged the proof, before RELATIVE reads it.
- Then RELATIVE (the address grammar and atoms every later lane reads), then DEFS, then EXPAND. DEFS
  and EXPAND share `schema/` and cannot run at once.

## Done when

- A relative address reads, prints canonically, resolves against its holder, and follows moves (address and patch
  conformance cases; the ref index and link integrity read it).
- A def and a use validate by their parameters and exposed names; removing a def in use is refused, renaming it
  rewrites its uses (patch conformance cases).
- `expand` gives the derived tree with overrides applied inner to outer, bounded by depth and nodes, cycles refused,
  instances shared by their inputs' hashes (a seeded property test against an oracle that expands by substitution).
- Change classes map an edit inside a def to its uses (`classifyChanges` with the ref index).
- `patch/refs.ts` split, every file of `repr` under 800 lines (`file-size` with no note).
- The Measurements below within budget.

## Gate 0

1. **D3, a parameter inside a body**: `(arg <name>)` as a data form of the kind the language names, accepted in any
   typed slot. Recommended: as the design says. Alternative: a typed `$param` atom (a fifth atom: every walker and
   codec again).
2. **D4, the cache key of an instance**: the def's meaning hash, the arguments' hashes, the overrides' hash and the
   resolved targets of the body's outward relative refs. Recommended: as the design says, measured on a language's
   largest corpus before EXPAND merges.
3. **D4, the bounds**: `maxDepth` 32 and a `maxNodes` default. Recommended: `maxNodes` 10^6, issues past it, never a
   truncation.
4. **D5, refs into an instance**: through exposed names only, a language exposing a whole body with `exposes: ['.']`.
   Recommended: as the design says.
5. **Plainness by place** (carried from slice-1): a shared column or ref prints tagged where a typed place alone would
   print it plain (`declaredColumnPlaces`, by object identity, in JSON and the S-expression). Recommended: decide it
   here, since EXPAND's shared instances make sharing common: plainness by place in every codec, one schema change, the
   codecs' conformance cases pinned.
6. **The language's cases**: which language's written definitions Gate 0 reads. Recommended: the first language that
   asks for definitions, its cases in the sources table in words.

## Measurements

| What | Path and test | Budget |
|---|---|---|
| `hashNode` of a 10^5-node tree with no definitions | `hash.heavy.test.ts` | within 2 % of the parent |
| the ref index build with relative refs, `scale.test.ts`'s spec | `scale.test.ts` | within 10 % of the parent with none |
| `expand` of 1,000 uses of 10 defs, 100 nodes each | `expand.heavy.test.ts` (EXPAND) | measured at EXPAND's start, budgeted at Gate 0 |
| a one-key override edit re-expanding one instance | `expand.heavy.test.ts` | the instance's size, not the tree's |

## Testing strategy

As slice-1's, with its fold-back: each lane's conformance cases, a seeded property test per mechanism with its medium
sweep and an independent oracle, the heavy rows above, and the whole workspace's quick and medium lanes at each
merge.
