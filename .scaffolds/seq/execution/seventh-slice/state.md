# State: the seventh slice

**Where it stands**: GATE 0 and GATE 1 done; LINK (`54c6b2e62`), FOLD (`bec552d99`) and BESIDE (`829febadc`, its fix
round `46fe65dd5`) merged; the shared base (core slice-4) merged (`03b508108`) and `under` moved onto core's `isUnder`
(`508a5e6f1`). Stopped at GATE 2: the author's look.

**In progress**: none.

**GATE 2's checks** (2026-12-10, the merged tree): `npx tsc -b`, `pnpm lint` (5 old warnings), `pnpm test:unit
packages/seq packages/struct` (8,042), `pnpm test:medium packages/seq/` (974), `pnpm build`, `pnpm check:workspace`,
`pnpm format:check`, the sizes and the scaffold checks: green but `file-size` (`input.ts` 1,514 lines, over 1,500 from
the base's 1,513). The orchestrator looked (light; Host link in dark): Host link (hover and selection both ways, Item 3
two ranges, no echo), Folded sections (the chevron opens, the menu's Fold folds), Ring beside its region (a press
centred the window, a drag on the arc panned it), Struct*'s sequence panel on 1TQN (hover both ways).

**For the author at GATE 2**:
1. The sizes past the plan's deltas, every raised target met: reading 336.4 → 337.7 kB (+1.3 against +0.5), headless
   1,069.2 → 1,073.9 (+4.7 against +1), default 1,731.7 → 1,739.9 (+8.2 against +3), minimal 1,257.4 → 1,264.5 (+7.1
   against +3); core slice-4's merge is in these. Recommended: accept (the targets hold).
2. `rows.line` (the folded line's height) sits in the rows layer's config; `section.line` may fit better. Recommended:
   move it to `section.line`.
3. The beside ring's blocks draw one grey, not "in their colours" (layouts, the beside ring's Defaults). Recommended: a
   fix item.
4. `input.ts` over 1,500 lines (from the base): a split by what changes together. Recommended: a fix item.
5. `section.folded` for the clash with `section.collapsed` (plan, Re-plan): the author may override.

**Next**: the author's look; then FIXES (`fixes.md`), the novice pass, the measurements, FINALIZE.

**Blockers**: none.
