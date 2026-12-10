# Lane TABS: tabs inside a view

**Model**: strong. Branch `ui7/tabs`. Beside you: TABLE (`components/table/`), ZOOM (`components/zoom/`), SMALL (meter,
legend, `SwitchRow`, icons, history, commands, params, tree rows, context-menu's mount); you never edit their files.

**Why**: components design C15: a part's tabs (worded or icon-only), one panel shown, overflow to a menu or one select.

**Read first**: `.scaffolds/ui/design/components.md` C15 and its Defaults; WAI-ARIA's Tabs pattern (from memory; no
network); the code: `dom/focus.ts` (`rovingFocus`), `dom/kept.ts` (`Kept`), `components/segmented/` (its fit and its
fallback to a select, `fits.ts`), `components/select/`, `components/context-menu/` (a menu from a button),
`components/toolbar/` (an overflow menu), the tooltip layer's `data-tip` use.

**You own**: `components/tabs/` (new: `tabs.tsx`, its css, `_spec/README.md`, `_stories/`, `_test/`).

**Items**:

1. **`TabStrip`**: `tabs` (items `{ id; label; icon?; hidden?: MaybeReactive<boolean>; disabled?: boolean | string }`,
   a reason string in the tip), `value: State<string>`, `iconOnly?`, `overflow?: 'menu' | 'select'`, `panel(id): Child`,
   `labels?` ("More tabs"). `role="tablist"`/`tab`/`tabpanel` with `aria-controls`/`aria-labelledby`; one tab stop;
   arrows (by the strip's orientation), Home, End move; Enter or Space selects (manual activation); a hidden tab takes no
   place and moves no other; panels of tabs seen before kept (`Kept`), the rest unbuilt.
2. **Overflow**: `menu` (tabs that do not fit behind a "»" button, order kept, the selected never in it; widths
   measured once per resize, a pure fit function tested with fed widths: jsdom boxes are zero); `select` (below the
   width of its tabs the strip is one select). Selected tab removed by `hidden`: the value is the caller's; say in
   the spec what the strip does (shows no panel? the first visible?): pick the first visible tab and write it to
   `value`, and test it.
3. **Spec**: `components/tabs/_spec/README.md` with heading `## 1. Tabs` (the rules above, terse), `## Configuration`.
4. **Stories**: `Components/Tabs/Worded`, `Components/Tabs/Icon only`, `Components/Tabs/Overflow` (eight tabs, two
   hidden, a width control 200–600, both overflows); axe clean (the package's story axe test picks stories up; check
   how `packages/ui` runs axe on stories and make yours pass).
5. **Size**: measured as an entry of its own: write `packages/ui/_measure/tabs.ts` exporting the strip, and report its
   size by `node packages/ui/_measure/sizes.mjs`-style bundling (do not edit `sizes.mjs`: report the figure; the
   orchestrator adds the row). Expected about 4 kB of its own over the stage's shared parts.

The orchestrator adds the package's export entries for `components/tabs/tabs.tsx` and `_test`: name them in the report
(`pnpm lint` and `node scripts/workspace/check.mjs` will flag them; that is expected until the merge).
