# State: the seventh slice

**Where it stands**: GATE 0 and GATE 1 done; LINK (`54c6b2e62`) and FOLD (`bec552d99`) merged; BESIDE merged, then cut
and reverted at the author's look (`f6e08ce05`, `27e7ec481`: two views, the application's layout and link; plan,
Re-plan); the shared base (core slice-4) merged (`03b508108`) and `under` moved onto core's `isUnder`
(`508a5e6f1`). GATE 2 passed; FIXES, the novice pass and the measurements done; `foldback.md` drafted.

**In progress**: none.

**GATE 2's checks** (2026-12-10, the merged tree): `npx tsc -b`, `pnpm lint` (5 old warnings), `pnpm test:unit
packages/seq packages/struct` (8,042), `pnpm test:medium packages/seq/` (974), `pnpm build`, `pnpm check:workspace`,
`pnpm format:check`, the sizes and the scaffold checks: green but `file-size` (`input.ts` 1,514 lines, over 1,500 from
the base's 1,513). The orchestrator looked (light; Host link in dark): Host link (hover and selection both ways, Item 3
two ranges, no echo), Folded sections (the chevron opens, the menu's Fold folds), Struct*'s sequence panel on 1TQN (hover both ways).

**GATE 2's answers** (the author, 2026-12-10, "as recommended on all four"): the sizes accepted (every raised target
met; headless 1,072.0, default 1,737.2, minimal 1,261.9, reading 336.8 kB); the folded line's height is `section.line`;
`input.ts` split (its geometry in `input-geometry.ts`); `section.folded` kept. BESIDE cut at the look.

**Next**: the author's word on `foldback.md` (B1–B5, the open section's name); then FINALIZE: reconcile, the record,
the next plan.

**Blockers**: none.
