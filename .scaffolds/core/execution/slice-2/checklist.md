# Checklist: slice-2

<!-- Stage 0: the design settled -->
- [x] GATE 0: the plan's questions answered against a language's cases; [definitions](../../design/definitions.md) out of Provisional (the authors' words in the tick's commit) ("Agree, maxNodes 10^7", 2026-12-08)
- [x] the design's independent review against `repr`'s spec and code, its findings fixed in the design (910b16f80: three reviews, four revisions)

<!-- Stage 1: addresses -->
- [x] **SPLIT** (strong) `patch/refs.ts` under 800 lines along its seams, no behaviour change: the tests unchanged pass; `file-size` with no note (9b01a17f0)
- [x] **RELATIVE** (strong) relative addresses: grammar, atoms, canonical printing, resolution, moves, link integrity (b439b040e)
- [x] GATE 1 (2026-12-09, merge of 13e7f72e1): the checks at every merge since RELATIVE; RELATIVE's review closed and its cost accepted; the spec read against D1, D2, D3, D5, D7 by a fresh agent (B6), the code and spec made true (GATE1), the design's stale lines fixed (47442b2d5)

<!-- Stage 2: definitions -->
- [x] **SPLIT-V** (strong) `schema/validate.ts` (784) split along its seams, no behaviour change, before DEFS (merge of 20a46033e)
- [x] **SPLIT-SPEC** (strong) `repr`'s spec (799 lines) split by area into files under 800 lines, no rule changed; the designs' `In the specs` pointers and `designs-in-specs.json` follow (merge of ce4623011)
- [x] **DEFS-SCHEMA** (strong) the hole and exposed forms, `DefinitionsSpec`, validation of defs and uses, the instance skeleton, the transitive uses, the ops' shapes in `schema` (merge of 9ebe65e7b)
- [x] **DEFS-INTEGRITY** (strong, after DEFS-SCHEMA) the override patch language, the ref index's name and use sites, link integrity through uses, re-validation of uses (transitive), merge and diff over a `set` (merge of d4ce4a44a)
- [x] **EXPAND** (strong, after DEFS-INTEGRITY) `expand`: substitution, overrides inner to outer, bounds, cycles, shared instances, change classes mapped to uses (merge of 7c5374ff7)
- [x] GATE 2 (2026-12-09, merge of 6279e98c8): the checks at every merge; EXPAND's review closed; the spec read against D4 and D6 by a fresh agent (B6), the code and spec made true (GATE2, reviewed), the design's stale lines fixed (a36ca94bd)

<!-- Last stage: measure, finalize -->
- [x] **the measurements** the plan's rows at full size against their budgets (every row within budget; findings)
- [x] the spec read whole against the design; `designs-in-specs` with none pending (SPECREAD, merge of 0a27bee78, reviewed)
- [x] GATE: last (2026-12-09, 80b5a0b78: the workspace's quick (19,164) and medium (1,098) lanes, core's heavy lane (78), `tsc -b`, lint, format, the workspace check and every instance check, all exit 0)
- [x] FINALIZE: the unticked items run, cut or carried; reconcile; `foldback.md` with the authors' decision; the gate;
      the record; `state.md`'s closing line; the next plan (none drafted: the authors' next ask) (2026-12-09)
