# Inventory: what a language reading and writing large trees still works around in `repr`

Needs found by a language on `repr` reading and writing a whole-cell model's tree (2.1 M placed copies, each a small
node with float32 attributes), each restated as `repr`'s own and read against `master`'s code (2026-12-10). Verdict:
**there**, **partly**, **missing**. "In" is Gate 0's question 1. A count formatter for people (a `util` need, not
`repr`'s) is `@molstar/ui`'s seventh slice's, which composes it.

| # | Need | On master | Verdict | In |
|---|---|---|---|---|
| R20 | **The S-expression printer at a rate**: printing a tree of 2.1 M small nodes takes 87 s, about 30 to 40 µs a node; a stored spelling of that size should print within the reader's order of time (the reader holds 18 MB/s and more, R16) | `layout` (`repr/codecs/sexpr/print.ts:253`) calls `flat(d)` at every level for a doc that does not fit, and `flat` (`:223`) walks the whole subtree again each time, unmemoized (`broken` is memoized, `:231`): a subtree's text is built once a level above it; `fill` (`:292`) builds each list's lines by concatenation; every float32 word goes through `float32Text` (`util/number.ts:112`), up to nine `toExponential` calls, three `Number` parses and three `Math.fround`s a value | partly (correct and round-tripping; quadratic in depth, and the float32 path dominates a node of float attributes) | yes |
| R21 | **A unit that opens with `/`**: a quantity per unit of time written `0.01/h` reads as a quantity, not silently as a symbol | `UnitPattern = /^\p{L}[\p{L}\p{N}^*./-]*$/u` (`repr/tree/values.ts:102`): a unit opens with a letter; `0.01/h` reads as the symbol `0.01/h` in the `typed` dialect, with no issue | missing (a grammar question: the unit `/h`, or the spelling `0.01h^-1`) | asked (question 2) |
| R22 | **A section's id left implied in printing**: a language whose sections are named by their head (`(cell …)` for the node of kind `cell` and id `cell`) prints them so and reads them back to the same tree | the printer writes the id a node holds (`(cell cell …)`); no language rule says a kind's id is its head; the reader assigns none | missing | yes |
| R23 | **`isUnder` exported**: whether an address is at or below another | `isUnder` in `repr/tree/address.ts:103`, used by `schema/validate-changes.ts` and `schema/override-run.ts`; not in `repr/tree`'s index (`tree/index.ts:15-28`); `patch/paths.ts` has its own | partly (built, not public) | yes |

Not asked of `repr`: the reader's own rate (R16, built); a language's spellings of its own forms (its printer's).
