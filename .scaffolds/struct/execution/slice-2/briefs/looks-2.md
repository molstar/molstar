# Lane LOOKS-2: carbon colors, the preview at scale, quick rows first, theme and background

**Model**: strong. **Owner**: LOOKS' agent, resumed after SETTINGS (back to back). **Base**: `struct-viewer` (`git
reset --hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later
one; stop otherwise). Branch `struct/looks-2`. Beside you: the lane named at launch.

**Why**: the author's batch, 2026-11-26 ([fixes.md](../fixes.md) Open, the batch's LOOKS-2 line): "lets add 'element
symbol' coloring option with 'element symbol' carbon colors too?"; "the preset preview on hover only really works for
small structures -- and doesn't really work when the command menu displays over the canvas. also the icons aren't
really telling"; "when i click styles, the UI i am actually interested in (the quick styles) is at the bottom of the
command menu (similar with the presets)"; "changing the theme from light/dark should also update the canvas
background".

**Read first**: your looks code as merged; v5's quick colors (element symbol with carbon by chain id, uniform, …:
`packages/plugin/ui/src/structure/quick-styles.tsx` and the element-symbol theme's `carbonColor` param); themes.md,
presets.md; the canvas's background and the UI theme's tokens.

**Items**, a commit at each, a test each that fails on the parent:

1. **Element symbol with carbon colors**: Color by's tiles offer element symbol with carbon by chain, by entity, by
   uniform (v5's `carbonColor` options), painted from their colors. Proof: tests.
2. **The preview at scale and in view**: a preset's hover preview on a large structure (the budget: a coarse preview,
   a lower detail, a part of it, or an honest "no preview: too large" with the reason) and visible while the menu is
   over the canvas (the menu moves or dims away from the structure during a preview, or the preview shows in the
   row's thumbnail); the thumbnails telling (each preset's own look, recognisable: painted from a small reference
   structure). Proof: tests; the budget's representative.
3. **Quick rows first**: Styles opens on the quick styles and Preset on the presets, the advanced rows below. Proof:
   tests of the group order.
4. **Theme and background**: switching light/dark switches the canvas background to the theme's (unless the person
   set one), and back. Proof: tests.
5. **Settings' search reaches the look** (SETTINGS' question, 2026-11-27): a search in Settings for a look setting
   ("fog", "outline") lists the canvas card's matching rows under their own heading, with a way there (open the card
   at that row), through the same `formSearch`. Proof: jsdom tests.

**How**: headless first; commands; the layout rules; nothing new in the minimal spec; code and specs cite spec
sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/looks-2`. Touches the looks views, the plugin's look and canvas features, their tests
and specs, themes.md and presets.md lines. Headers, hot files, stash, network, pane: as every brief.

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks), `pnpm check:layout` alone at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system.

**Report** (under 400 words): commits; each item with its proof; checks; the changelog text; what to look at in the
pane.
