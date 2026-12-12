# Lane INPUT: the wheel's modifiers and pixels, the pinch's centre

**Model**: strong (every app's wheel and touch). **Base**: this slice's branch at the orchestrator's head. Branch
`core/slice-5-input`. SPHERE and BYTES run beside you; no file is shared.

**Why**: slice-5, stage 1; [drafts/outside-repr.md](../drafts/outside-repr.md) I1–I3, Gate 0's questions 3–5.

**Read first**: I1–I3; `util/input/input-observer.ts` (`onMouseWheel`, `normalizeWheel`, the touch handlers, `PinchInput`,
`WheelInput`), its test; every reader of `WheelInput` and `PinchInput` in the workspace (search: the trackball in
`@molstar/graphics`, the apps', Seq\*'s).

**Items**, a commit at each:

1. **I1**: modifiers from the wheel event. Proof: a jsdom case, a wheel with `ctrlKey` and no key event reads
   `control: true`; fails on the parent.
2. **I2**: as Gate 0 answered. Proof: cases of 4 px and 100 px without `wheelDelta`, a line delta, a legacy event; the
   expected spins; the 4 px case fails on the parent.
3. **I3**: `centerX`, `centerY`. Proof: a two-touch pinch on an element offset by (40, 30): the centre in its pixels.
4. **The readers**: each named in the report with what changes there (the trackball's zoom per trackpad event if I2's
   spin changes); a line in `.v6/plans/breaking-v6-changes.md` drafted for the orchestrator where the answer is a
   change.

**Where**: a worktree on `core/slice-5-input`. Touches `input-observer.ts`, its test. Hot files never staged. Never
touch the network.

**Checks**: `pnpm test:unit packages/core/src/util/input`; the whole workspace's quick lane (`pnpm test:unit`: every
reader); the type check, lint, format, workspace and instance checks.

**Commit as you go.** **Stop when** green, or the same check failed twice, or a step is refused.

**Report** (under 400 words): commits; items with proofs; the readers and what changes; the breaking-change line; the
changelog text; followups.
