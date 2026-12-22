# Lane IDKEYS: a short id is found by its number beside a long one

**Size**: normal. **Base**: the head the orchestrator gives (SEQOWN merged), on `upstream/idkeys`, in a worktree of its own.

**Goal**: a row asked for by the number it was written as is found, whether or not its list also holds a long id.

**The fault**: one long id makes its column text, short ids too, so the row written `7` has the key `'7'`; a key is compared as an
identity (`keyFits`, `packages/seq/core/src/theme/ids.ts`), so `(item :id 7205…001)` finds its row and `(item :id 7)` finds
nothing, with no message. Fields agree already (`operandFits`).

**The rule to build, unless the code refuses it**: a key is its own id's form, whatever its column became: a short integer stays a
number, a long one is its digits. The column's text is for readers of a field; a key is made from the value as written. Then 7 and
`"7"` stay two elements where a source wrote both, and `keyFits` stays as it is. If a source's values are gone by the time keys
are made (a dictionary column, a file), keep what tells them apart there, or, failing that, the lookup takes an integer as the
column did; say which and why.

**Items**, red tests first:

1. Every way rows get keys: inline ranges, pairs, records (JSON and tables), a `uint64` column, seq data. For each, a list
   `[long, long, 7]` as ids: found by `7`, by `7n`, by the long id; the same list without a long id gives the same keys.
2. Every way a key is asked for: a layer's filter, a query, `except`, a selection or a mark naming an element, a link or a stored
   story, a key in a template, a table's row picked in another view. A key kept in a saved document still finds its row.
3. **7 and "7" both written** in one source, with a long id: two elements, each found by its own form.
4. **Core**: a short id looked up in an untyped list that holds a long one (`7n` kept, looked up by 7). Through `columnItem` and
   where declared it works (`tree/_test/id-columns.test.ts`); fix where a lookup reads the list as it is, or say which reader is
   meant to be used, by a test.
5. `packages/seq/core/_spec/data.md`, Long integers, and core's spec if 4 changes it, in the same commits.

**Files**: `packages/seq/**`, `packages/core/src/repr/**`. Not: `packages/ui`, `packages/struct`, the hot files.
**Checks**: the touched tests; `check edit` for seq and core. **Rules**: the loop, Always.
**Report**, under 300 words: the rule chosen and why, each way in items 1 and 2 with its proof, what was not reached, the
changelog text.
