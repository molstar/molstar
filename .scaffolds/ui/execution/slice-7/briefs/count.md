# Lane COUNT: counts in words

**Model**: fast. Branch `ui7/count`. Beside you: LINE, STAGE, STRIPS (all in `packages/ui/src/stage`, `shell/`,
`status/selection-*`, `components/cut-text`); you never edit their files.

**Why**: components design C21: a tree, a table, a legend and the status line say counts alike. Agreed with core's
session: `formatCount` goes into `packages/core/src/util/number.ts` itself (core's own work there is committed).

**Read first**: `.scaffolds/ui/design/components.md` C21; `packages/core/AGENTS.md`; `packages/core/src/util/number.ts`
and its tests; `packages/ui/src/status/` (where the status line writes counts: search `toLocaleString` and plurals).

**Items**, a commit each:

1. **`formatCount(n, options?)`** in `@molstar/core`'s `util/number.ts`: `{ style?: 'exact' | 'short'; of?: number;
   estimate?: boolean; locale?: string }`; exact with the locale's separators ("24,512"); short by
   `Intl.NumberFormat`'s compact notation ("24.5K"); `of` gives "1,000 of 24,512" (both parts in the style); `estimate`
   prefixes "≈"; `en-US` by default; formatters cached per locale and style (no allocation of a formatter per call).
   A quick test of every form and three locales (`en-US`, `de-DE`, `cs-CZ`), non-finite and negative inputs.
2. **Its spec**: a section "Counts in words" in core's util spec (`packages/core/src/util/_spec/README.md`: create it
   if absent, as a short README that also lists the existing `assets.md`).
3. **The status line on it**: `@molstar/ui`'s status counts (the selection bar's count belongs to LINE: leave it; the
   status line's own figures) through `formatCount`; tests unchanged or updated to the same text.

The file headers: `util/number.ts` likely has David Sehnal and 2026 already; check. No `package.json` change: the
export is through core's existing `./util` or `./*` entry (say which).
