# Lane HEADS: dotted namespaces and operator kinds of data forms

**Model**: strong (every codec's reading and identity). **Base**: `claude/core-repr-needs-2-694a35` at the
orchestrator's head (`git reset --hard claude/core-repr-needs-2-694a35` first, then `git log --oneline -1` shows
`0cf800896` or later; stop otherwise). Branch `core/heads` in `.claude/worktrees/core-heads`. RECORDS may run beside
you later, in other files (the plan's "Files apart").

**Why**: slice-3, stage 1; [heads](../../../design/heads.md), H1 and H2 (Gate 0, 2026-12-09: "Agree as
recommended"; the twelve operators).

**Read first**: the design whole (it is the rule; this brief does not restate it); `repr`'s spec: README › The tree,
Addresses (the operator-heads line), codecs.md › Atoms' spelling and Codecs, schema.md › Schema and Validation;
`tree/node.ts`, `tree/address.ts`, `tree/atoms.ts`, `codecs/*`, `codec/remarks.ts`, `codec/conformance.ts`,
`schema/check.ts`, `schema/definitions.ts` (the exposed step only), `builder/builder.ts`.

**Items**, a commit at each:

1. **H1 the pattern**: `KindPattern` and `kindNamespace` per the design's grammar; every site the design's
   Consequences names reads it; `foreignKey` keeps its prefix rule. Proof: `tree.test.ts` cases (`a.b:c`,
   `a.b.c:d`; refused `a.:b`, `.a:b`, `a..b:c`, `a:b.c`, `A.b:c`, `a.b:c:d`); a codec conformance case with a
   dotted kind, a dotted extension param key (quoted) and a dotted remark type, through every codec.
2. **H2 the set and the predicate**: `OperatorKinds` the twelve, `isOperatorKind`; one data-form predicate joining the
   caller's `dataForms` with the operators, used at every reader site the design names; the head-token rule
   (`(/ a b)`, `(/ /a /b)`, `(/(x) 1)` refused). Proof: S-expression reader tests in both dialects; codec conformance
   cases per the design's Consequences (each operator; nested; in a param, list, args, custom, slot; params with a
   node arg; empty args).
3. **H2 shape**: an operator node with an id or children refused by kind in JSON, MessagePack, CBOR
   (`repr.tree.node.shape`), `assertPrintable` throwing; the patch work's insert/replace refusing one as a child
   (`repr.patch.op`). Proof: cases in each codec's tests and the patch suite.
4. **H2 addresses**: every operator heads a form inside an address; a dotted head too; printed canonically. Proof:
   address suite cases.
5. **H2 languages**: `checkLanguage` takes an operator kind with `data` (and `ids` absent or forbidden), refuses one
   without; validation reports an undeclared operator in the tree as `kind.unknown`; inside an address untouched.
   Proof: `check` and validation tests; a patch suite `set` of a param holding an operator form, with its inverse.
6. **The spec**: the design's In the specs rows (README › The tree, Addresses; codecs.md › Atoms' spelling;
   schema.md › Schema), rules and reasons only, no history, no composer's or language's name; the Addresses line
   "never a node's kind in a tree" rewritten. Proof: the diff.

Every new test is shown failing on the parent (or with its fix reverted), named in the report. The pinned hash test is
never edited; no stored hash may move (stop and ask if one would).

**How**: reuse `@molstar/core`'s helpers; a file past 800 lines is a question in the report. Composers: search
`packages/**`, `apps/**`, `cli/**`, `servers/**` for `KindPattern`, `OperatorKinds`, `kindNamespace` and list each
site with what changes there (the design says Seq\*'s extension-name pattern and Struct\*'s transformer mapping stay).
Performance: measure the parent first, then yours: `msgpack.heavy.test.ts`, `cbor.heavy.test.ts`, and a heavy row you
add for the S-expression and JSON reads of a 10^5-node tree (budget within 3 % of the parent); `hash.heavy.test.ts`
(within 2 %). One heavy run at a time.

**Where**: the worktree on `core/heads`. Touches `packages/core/src/repr/{tree,codec,codecs,builder}/`,
`schema/check.ts`, `schema/definitions.ts` (the exposed step's pattern only), `patch/work.ts` (the node check only),
their tests, the codec and address conformance suites, and the spec sections above. Out of scope: every other
`schema/`, `def/`, `patch/` file (RECORDS's); the work folder, `.v6/changelogs/`, `packages/core/package.json`,
`pnpm-lock.yaml`, `TODO.md` (name what you need in the report). Headers: the root `AGENTS.md` rule: every file you modify gets
`@author David Sehnal <david.sehnal@gmail.com>` (the git user) if not already there, and its copyright years extended
to 2026. Never touch the network. Write only in
your worktree and your own temporary space; logs to files named `heads-*` in your own space.

**Checks**, each its own command from the worktree root, green only on exit 0 with a non-zero test count;
`npx tsc -b --force` once at the start: `pnpm test:unit packages/core` (edit loop), then `pnpm test:unit` (the whole
workspace), `pnpm test:medium`, `npx tsc -b`, `node scripts/workspace/assets.mjs`, `pnpm lint`, `pnpm format:check`,
`pnpm check:workspace`, `node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/core`,
`node .scaffolds/_method/_checks/no-design-citations.ts --instance .scaffolds/core`, and the heavy rows above
(`pnpm test:heavy packages/core/src/repr` after `npx tsc -b`). All were green at the base (quick 19,164, medium 1,098).

**Commit as you go**, your own paths only (`git commit -- <paths>`), each item before the next, ending each message
with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the
permission system (report it; don't work around it).

**Report** (under 900 words): commits; each item with its proof and the test shown failing on the parent; each check
with exit code and test count; the measurements, parent and yours; composer sites; changed expectations with why;
what you left out; drift between design, spec and code; the changelog text (one line for `.v6/changelogs/`).
