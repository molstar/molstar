# Util: the specification

`@molstar/core/util`: generic helpers (arrays, strings, numbers, assets, UTF-8). The code is the truth for how; this
file records the rules the code relies on, each with its reason.

| File        | What                                           |
| ----------- | ---------------------------------------------- |
| `assets.md` | the asset manager, its references and policies |

## Counts in words

- **Counts in words** (`formatCount(n, options?)`, `util/number.ts`, imported as `@molstar/core/util/number`):
  `{ style?: 'exact' | 'short'; of?: number; estimate?: boolean; locale?: string }`. Exact writes the locale's
  separators ("24,512"); short is `Intl.NumberFormat`'s compact notation, one fraction digit at most ("24.5K"); `of`
  gives "1,000 of 24,512" with both parts in the style; `estimate` prefixes "≈". A negative or non-finite count is
  written as `Intl` writes it. `en-US` by default, because the packages' words are English; an app passes its own
  locale. One `Intl.NumberFormat` per locale and style is cached, never one per call. Why in core: a tree, a table, a
  legend, a status line and the layers below the UI say counts alike, and a formatter per call allocates in a hot row.
