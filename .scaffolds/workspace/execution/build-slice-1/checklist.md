# Checklist: build slice-1

<!-- Stage 0 -->

- [x] the plan: the needs re-checked against master (`a81da22aa`), the approach and tests per need

<!-- Stage 1 -->

- [x] **CHECK-1** the checks resolve asset imports themselves; `check:workspace` green after `tsc -b` alone (98e3437bc)
- [x] **U43** module workers, `molstar.copy`, `THIRD-PARTY-LICENSES.txt`; the fixture app's test (045d96033)

<!-- Last stage -->

- [x] the docs (`workspace-usage.md`, `workers.md`), the changelog entry (045d96033, this commit)
- [x] the checks: format, lint, `tsc -b`, the quick lane of the touched scripts, `check:workspace`, `pnpm build`
