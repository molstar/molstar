# Lane STORED: the stored S-expression

**Model**: strong. **Base**: `core/scaffold` after REMARKS's merge. Branch `core/stored` in `.claude/worktrees/core-stored`.
Beside you: CBOR part 2 (`codecs/cbor`) and ROWS (`patch/`); you touch `codecs/sexpr` and `tree/atoms.ts` only.

**Why**: slice-1, stage 2; [spellings](../../../design/spellings.md), S2 (Gate 0 Q9; comments read by the stored codec
only, the authors, 2026-12-08: "Agree all four").

**Read first**: S2; [remarks](../../../design/remarks.md) M4; [atoms](../../../design/atoms.md) A5; the spec's Codecs and
Atoms' spelling; `codecs/sexpr/sexpr.ts` and its tests.

**Items**, a commit at each:

1. **`sexprCodec({ stored: true })`**: no elision (`elides: false`), every column whole as its tagged literal; the
   people's printing unchanged. Proof: the conformance suite whole with no case skipped as elided.
2. **Floats**: each float32 and float64 printed by the shortest text that reads back to the same bits. Proof: a seeded
   sweep of bit patterns (float32 and float64, NaN canonical as `nan`, ±0, subnormals) round-tripping exactly.
3. **Canonical printing**: `PrintOptions.order: 'declared'` orders params by the kind's declaration (with
   `PrintOptions.language`); one node a line past the width. Proof: two equal trees built in different key orders
   print alike with it.
4. **Comments**: the stored codec reads `;` runs and `(@…)` forms as remarks (`ReadOptions.remarks`) and prints them
   back at their anchors. Proof: round trips by both hashes of texts with comments at every anchor, two comments at
   one anchor, a comment with data.
5. **The spec**: Codecs, the S-expression's two printings. Proof: the diff.

**How, Where, Checks, Commit, Stop, Report**: as [atoms.md](atoms.md)'s.
