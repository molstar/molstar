# Checklist: slice-3

<!-- Stage 0: the designs settled -->
- [x] GATE 0: the plan's questions answered; [heads](../../design/heads.md), [record-kinds](../../design/record-kinds.md) and [child-places](../../design/child-places.md) agreed into `design/` (the authors' words in the tick's commit) ("Agree as recommended", 2026-12-09)
- [x] the designs' independent review against `repr`'s spec and code, its findings settled in the designs (122559f07, 0cf800896; the six calls agreed: "Accept all six")

<!-- Stage 1: the blocking needs -->
- [x] **HEADS** (strong) dotted namespaces and operator data forms: the pattern, the closed list, every codec and the address reader, the language check, conformance cases, the spec (merge 6c8e55fc6)
- [x] **RECORDS** (strong, beside HEADS) the record kind read at `parameters`, `with` and `exposes` by every pass; definitions conformance cases in both spellings; the spec (merge b83471511)
- [x] GATE 1: the checks at every merge; both reviews closed; the spec read against H1, H2 and G1 by a fresh agent, its fixes a lane of their own; the three needs reported with the branch and commits (2026-12-09, merge 891f4115d: quick 19,228, medium 1,098, `repr` heavy 48, every check exit 0)

<!-- Stage 2: child places -->
- [x] **PLACES** (strong) insert, remove and move by index (and R18: no empty list left by a patch); `diff` among id-less children, bounded; the classes; `merge3`'s child list as one key; conformance cases and the laws' generators; the spec (merge df8e140e6)
- [x] GATE 2: the checks; PLACES's review closed; the spec read against P1–P4 by a fresh agent, its fixes a lane of their own (merge b7be5e913)

<!-- Stage 3: spellings (R16, R17; the authors, 2026-12-09) -->
- [ ] the designs [column-alignment](../../design/column-alignment.md) and [reader-throughput](../../design/reader-throughput.md) agreed into `design/` ("Agree both", 2026-12-09), independently reviewed
- [x] **ALIGN** (strong) the CBOR writer's `aligned` padding, the reader's view rule, the conformance check of views; the spec
- [x] **THROUGHPUT** (strong, beside ALIGN) the S-expression reader profiled and sped up to its budget, its rules unchanged (the differential fixture); the heavy guard
- [x] GATE 3: the checks; both reviews closed; the spec read against L1 by a fresh agent, its fixes a lane of their own (merge f9792b132)

<!-- Last stage: measure, finalize -->
- [x] **the measurements** the plan's rows at full size against their budgets (PERF for the one row out)
- [x] **VALIDATORS** (strong) range-validators V1 in `util/assets-range.ts` and `util/internal/range-pages.ts`; tests; assets §10
- [x] the spec read whole against the designs; `designs-in-specs` with none pending (SPECREAD)
- [x] GATE: last (the workspace's quick and medium lanes, core's heavy lane, `tsc -b`, lint, format, the workspace check and every instance check)
- [x] FINALIZE: the unticked items run, cut or carried; reconcile; `foldback.md` with the authors' decision; the gate;
      the record; `state.md`'s closing line; the PR message drafted for the authors
