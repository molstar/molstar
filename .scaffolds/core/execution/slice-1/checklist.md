# Checklist: slice-1

<!-- Stage 0: designs -->
- [x] the scaffold, the sources and six drafts (atoms, remarks, spellings, change-classes, column-ranges, definitions) (a4e7c93ab)
- [x] the drafts' independent review against `repr`'s spec and code, its findings fixed in the drafts (807ff1ca4)
- [x] GATE 0: the drafts agreed into `design/`, the plan's questions answered (the authors' words in the tick's commit)

<!-- Stage 1: values and identity -->
- [x] **ATOMS** (`briefs/atoms.md`, strong) the four atoms, their hashes, dialects, spellings, param types; the composers' type sites; `packages/core/AGENTS.md` (b2204e5b7)
- [x] **REFS** (`briefs/refs.md`, strong) refs as address atoms: normalization, the ref index, rewriting, link integrity, merge; Seq\*'s sites moved (a9a7791e0)
- [x] **REMARKS** (`briefs/remarks.md`, strong) remarks and anchors, `hashRemarks`, `revisionOf`, the `remark` op, `Changes.remarks`, diff and merge over remarks, remarks in the codecs (e33de4637)
- [x] GATE 1 (e33de4637)

<!-- Stage 2: spellings and patches -->
- [x] **CBOR** (`briefs/cbor.md`, strong) `data/cbor` and `repr/codecs/cbor`, the tag block, the conformance suite, the fuzz, the throughput test (cc27c5be3)
- [x] **STORED** (`briefs/stored.md`, strong) the stored S-expression: whole columns, canonical printing, comments as remarks (66388b2d5)
- [x] **ROWS** (`briefs/rows.md`, strong) `set-rows`, its inverse and patch tree, `ParamChange.rows`, the heavy row (53b92ffef)
- [x] **CLASSES** (`briefs/classes.md`, strong) `Changes.reordered` and `rewritten`, `classifyChanges`, `KindSpec.ordered`, the oracle test (1e0b49d62)
- [x] GATE 2 (385513210)

<!-- Last stage: measure, finalize -->
- [x] **the measurements** the plan's rows at full size against their budgets (886deaaa5)
- [x] the spec read whole against the five designs; `designs-in-specs` with none pending (9a14752b3)
- [x] GATE: last (2026-12-08: every check exit 0)
- [x] FINALIZE: the unticked items run, cut or carried; reconcile; `foldback.md` with the authors' decision; the gate;
      the record; `state.md`'s closing line; slice-2's plan (2026-12-08)
