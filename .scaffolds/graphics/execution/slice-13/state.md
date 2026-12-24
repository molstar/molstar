# State: slice-13

Branch: `claude/mol-star-occlusion-artefact-5b5079`   Head: `39f7efabd`

## Where it stands

Every item of both stages committed, a commit each ([checklist.md](checklist.md)); what each found and measured is in
[findings.md](findings.md). The first commit is the one published (the near plane's line); the seven after it are on the
work's branch alone and have not run in CI. The WebGPU occlusion tests and the native GL suites pass on the machine
they were written on. The independent review is read, its findings verified: fixed, or open items in `findings.md`.

## In progress

Nothing.

## Next

1. The last gate: the author's, with the questions of `findings.md`.
2. Finalize: the open items to `packages/graphics/TODO.md`, the rules the code now follows into
   `packages/graphics/_spec/effects.md` (the packed texel, the tangent plane, the levels in reach, the kernels), the
   record.

## Blocked

Nothing.

## Verify

`node .scaffolds/_method/_checks/links.ts`; the instance's checks (`../../AGENTS.md`).
