# Lane ATOMS: the four atoms, their hashes, spellings, dialects and param types

**Model**: strong (a design's core: values and identity). **Base**: `core/scaffold` at the orchestrator's head
(`git log --oneline -1` shows `core/scaffold`'s head or later; stop otherwise). Branch `core/atoms` in
`.claude/worktrees/core-atoms`. Nothing beside you.

**Why**: slice-1, stage 1; the design [atoms](../../../design/atoms.md), A1, A2, A4, A5, A6 (A3's refs are the next
lane, REFS: here an address atom is a value only). Agreed at Gate 0 and after the designs' review (the authors,
2026-12-08: "agree the rest as recommended", "Agree all four").

**Read first**: the design whole; `packages/core/src/repr/_spec/README.md` (The tree, Values, Identity, Atoms' spelling,
Addresses, Schema, Normalization, Codecs, Builder); `packages/core/src/repr/tree/{node,atoms,hash,column,address}.ts`,
`schema/{language,normalize,validate}.ts`, `codecs/{json,sexpr,msgpack}`, `codec/conformance.ts`, `patch/work.ts`
(`setIn`, `valueHeight`).

**Items**, a commit at each:

1. **The types first**: `Sym`, `Quantity`, `AddressAtom`, `Bytes`, their constructors (`sym` interned, `quantity`,
   `address`, `bytes`) and guards in `tree/`, exported from `@molstar/core/repr/tree`; `Atom` widened. Each a frozen
   object of a private class. Proof: a type test (`@ts-expect-error` for misuse) and a test of interning and freezing.
2. **Every generic walker checks the four classes first** (A6's list: `isPlainObject`, `isNode`, `canonicalValue`,
   `valuesEqual`, `setIn`'s record branch, `valueHeight`, the normalizer's and validator's record walks, the
   encoders). Proof: a seeded test putting each atom at every value position (param, list, record, `custom`, a data
   form's args, a table's extra column) through hash, equality, normalize, validate, `applyPatch` `set`, each codec.
3. **Hash**: the canonical text's prefixes for the four (`y`, `q`, `@`, `b` as the design gives, collision-free with
   the existing tokens); the pinned test untouched and green; one pinned hash per atom added. Proof: the pinned tests.
4. **JSON**: `$sym`, `$q` (`[value, unit]`, the value by the `$number` rule when special), `$addr`, `$bytes` (base-64);
   malformed ones `repr.tree.value.tag`. **MessagePack**: `0x1b` symbol, `0x1c` quantity, `0x1d` address; bytes as
   `bin`. Proof: conformance cases for every atom, both codecs; the plain-value hook's handling stated in its test.
5. **The S-expression and addresses**: the dialects (`atoms: 'strings' | 'typed'` on `ReadOptions`, `PrintOptions`,
   `parseAddress`), the unit grammar, the tagged forms `(:$sym …)`, `(:$q …)`, `(:$addr …)`, `(:$bytes …)` read in
   both dialects; ids, kinds, keys and address id steps always strings; the printer bare only where the reader's
   dialect gives the atom back. Default `strings`: every existing sexpr and address test passes unchanged. Proof: a
   table-driven test of A5's table both ways, round trips by hash in both dialects, the `94A`, `0x10`, `0.51/s`,
   `2eV`, `kT/nm2`-inside-an-address cases.
6. **Schema**: `symbol`, `quantity`, `bytes` param types (`checkLanguage`, validation, `ParamValue` typing; a number
   with a unit `number | Quantity`); normalization: a string in a `symbol` slot to a symbol, a symbol in a `string`
   slot to its name, a quantity in a `string` slot to its printing, a quantity string in a `number`+`unit` slot to a
   quantity; `UnitsHook.accepts`. Proof: schema tests by code, severity and path.
7. **The spec**: the sections the design's `## In the specs` names (Values, Identity, Atoms' spelling, Schema,
   Codecs), rewritten for what this lane built; "Refs" left for REFS. Proof: the diff of `_spec/README.md`.
8. **`packages/core/AGENTS.md`**: short: what `@molstar/core` is, its folders and specs, and one line pointing to its
   development scaffold `.scaffolds/core` (agent context, never cited by code). Proof: the file.

**How**:
- reuse core's helpers (base-64 in `util/` if present, `hash-functions`); no dependency;
- a file past 800 lines is a question in the report, past 1,000 split first as a pure move (`tree/address.ts` is 900);
- the performance representative: `hash.heavy.test.ts` (heavy, `// @module-tag heavy`, `itWithin`): `hashNode` of a
  10^5-node tree with none of the atoms, measured on the parent first (report both figures; budget within 2 %);
- composers: `Atom`'s widening reaches Seq\* and Struct\*'s plugin by type errors; fix each at its site, keeping its
  behaviour, and list them. Refs stay strings in this lane.

**Where**: your worktree only. Touches `packages/core/src/repr/**`, `packages/core/AGENTS.md`, composer sites the type
check names. Headers: the Mol\* header, `@author David Sehnal <david.sehnal@gmail.com>` already there or added, years to
2026. Hot files never staged: `pnpm-lock.yaml`, `package.json` files, `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `CHANGELOG.md`, `.scaffolds/`. Never touch the network.

**Checks** (each its own command, exit 0 with a non-zero test count; `npx tsc -b --force` once at the start):
`pnpm test:unit packages/core packages/seq packages/struct packages/io cli/seq-render`; `npx tsc -b`; `pnpm lint`;
`pnpm format:check`; `node scripts/workspace/check.mjs`; `node .scaffolds/_method/_checks/file-size.ts --instance
.scaffolds/core`; `node .scaffolds/_method/_checks/no-design-citations.ts --instance .scaffolds/core` (stage first);
`pnpm test:heavy packages/core/src/repr` after `npx tsc -b` (once, at the end). At the base all were green but heavy,
which you run on the parent for the figure.

**Commit as you go**, your paths only (`git commit -- <paths>`), messages ending with
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`. **Stop when** the checks are green, the same check failed
twice after a fix, or a step is refused (report it; don't work around it). Stop and ask (in the report) for: a stored
hash that would move, an API the design does not name, a composer behaviour that changes.

**Report** (under 600 words): commits; each item with its proof and the test shown failing on the parent; each check
with its exit code and test count; the heavy figures (parent and head); composer sites changed; questions.
