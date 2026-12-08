# Drafts: slice-1

The designs at Gate 0, each from the method's [design template](../../../../_method/design.md), each restating the
needs of the [sources table](../../../sources/README.md) as `repr`'s own. Agreed at Gate 0, each moves to
`design/<topic>.md` and leaves this folder.

| Draft | Needs | Builds in |
|---|---|---|
| [atoms](atoms.md) | R1–R4: the symbol, quantity, address and bytes atoms; two text dialects | slice-1, stage 1 |
| [remarks](remarks.md) | R5: remarks, the meaning hash and the remark hash, revisions named by both | slice-1, stage 1 |
| [spellings](spellings.md) | R6, R7: the CBOR codec; the stored S-expression with its comments | slice-1, stage 2 |
| [change-classes](change-classes.md) | R8: change classes from a patch's net changes | slice-1, stage 2 |
| [column-ranges](column-ranges.md) | R9: `set-rows` on a column, dense or sparse | slice-1, stage 2 |
| [definitions](definitions.md) | R10, R11: relative addresses; definitions, uses, expansion (**Provisional**) | slice-2 |

Nothing here is drawn: no mock, no Defaults section; each draft's examples are types, compiled by its lane before the
code, and conformance cases.
