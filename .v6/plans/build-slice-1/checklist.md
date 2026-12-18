# Checklist: build slice-1

<!-- Stage 0 -->

- [x] the plan: the needs re-checked against master (`a81da22aa`), the approach and tests per need

<!-- Stage 1 -->

- [ ] **CHECK-1** the checks resolve asset imports themselves; `check:workspace` green after `tsc -b` alone
- [ ] **U43** module workers, `molstar.copy`, `THIRD-PARTY-LICENSES.txt`; the fixture app's test

<!-- Last stage -->

- [ ] the docs (`workspace-usage.md`, `workers.md`), the changelog entry
- [ ] the checks: format, lint, `tsc -b`, the quick lane of the touched scripts, `check:workspace`, `pnpm build`
