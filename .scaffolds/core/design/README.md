# Designs

One file per topic. A design says what is true and why: intent, precedents, the decision, rejected alternatives,
consequences, tensions (§design-first), from the method's [template](../../_method/design.md). No status field: what is
here is agreed; drafts live in `execution/<work-id>/drafts/` until the authors agree them. Core draws nothing, so a
design has no Defaults section and no mock; its examples are compiled types and conformance cases.

**Invariant from the language layer**: every design says what `repr` is and does, in names a third language with a
different domain reads right; a language's use of a mechanism stays in the language (manifest, §language-invariant,
§core-own-terms).

| Design | Covers |
|---|---|
| [atoms](atoms.md) | a symbol, a quantity, an address and bytes; two text dialects; refs as address atoms (R1–R4) |
| [remarks](remarks.md) | remarks and their anchors; the meaning hash and the remark hash; revisions named by both (R5) |
| [spellings](spellings.md) | the CBOR codec and its tag block; the stored S-expression with its comments; an implied id; a unit after a slash; the address test (R6, R7, R21–R23) |
| [change-classes](change-classes.md) | six classes read from a patch's net changes (R8) |
| [column-ranges](column-ranges.md) | `set-rows` on a column, dense or sparse, with its inverse (R9) |
| [definitions](definitions.md) | relative addresses; definitions, uses, expansion, the surface and exposed names; plainness by place (R10, R11) |
| [heads](heads.md) | a kind's dotted namespace; the closed operator kinds of data forms (R12, R13) |
| [record-kinds](record-kinds.md) | a node of a named kind read as the record of its params at a definition's keys (R14) |
| [child-places](child-places.md) | insert, remove and move by index among siblings with no id; diff, classes and merge over them (R15) |
| [column-alignment](column-alignment.md) | the CBOR writer's padding before a typed column, so every column decodes as a view (R17) |
| [reader-throughput](reader-throughput.md) | the S-expression reader and printer held to a measured rate, their rules unchanged (R16, R20) |
| [range-validators](range-validators.md) | a range reader gives the validators of the revision it reads (R19) |
