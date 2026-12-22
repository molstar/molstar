# Lane IDKEYS: a short id is found by its number beside a long one

**Size**: normal. **Base**: the head the orchestrator gives (SEQOWN merged), on `upstream/idkeys`, in a worktree of its own.

**Goal**: a row asked for by the number it was written as is found, whether or not its list also holds a long id.

**The fault**: one long id makes its column text, short ids too, so the row written `7` has the key `'7'`; a key is compared as an
identity (`keyFits`, `packages/seq/core/src/theme/ids.ts`), so `(item :id 7205…001)` finds its row and `(item :id 7)` finds
nothing, with no message. Fields agree already (`operandFits`).

**The rule**: keys stay as they are (a source's id as text, a row without one by its number), so what was saved still matches; a
lookup's integer meets a text key by its digits, as it meets a field (`operandFits`), and a number key equal to it; text meets
text only. No lookup reads the rest of the list. In a source that wrote both 7 and `"7"` the integer finds both: seen and rare,
against a silent miss. Not a key of its written form: that made saved addresses miss, and one row's answer hang on another's.

**Items**, red tests first:

1. Every way rows get keys: inline ranges, pairs, records (JSON and tables), a `uint64` column, seq data. For each, a list
   `[long, long, 7]` as ids: found by `7`, by `7n`, by the long id, as in the same list without a long id.
2. Every way a key is asked for: a layer's filter, a query, `except`, a selection or a mark naming an element, a link or a stored
   story, a key in a template, a table's row picked in another view. A key kept in a saved document still finds its row.
3. **7 and "7" both written** in one source: the integer finds both, the text its own.
4. **Core**: a short id looked up in an untyped list that holds a long one (`7n` kept, looked up by 7). Through `columnItem` and
   where declared it works (`tree/_test/id-columns.test.ts`); fix where a lookup reads the list as it is, or say which reader is
   meant to be used, by a test.
5. `packages/seq/core/_spec/data.md`, Long integers, and core's spec if 4 changes it, in the same commits.

**Files**: `packages/seq/**`, `packages/core/src/repr/**`. Not: `packages/ui`, `packages/struct`, the hot files.
**Checks**: the touched tests; `check edit` for seq and core. **Rules**: the loop, Always.
**Report**, under 300 words: the rule chosen and why, each way in items 1 and 2 with its proof, what was not reached, the
changelog text.
