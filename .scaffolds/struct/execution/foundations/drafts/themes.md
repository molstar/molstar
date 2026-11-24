# Themes and looks: providers, one palette in the scene, layers as nodes over targets

**Provisional: for review with the other drafts.**

## Intent

A person colors a structure by chain, by confidence or uniformly; picks a palette that suits a colorblind reader;
paints a binding site orange and makes the rest half transparent without making components; sees the colors before
choosing them; and finds all of it again when the session reopens. This draft says what a theme is in the plugin,
where the data palette lives (resolving a contradiction between features.md and session.md), what a style layer is in
the tree, how the theme picker decides what applies, how extensions add themes, and how the canvas and the UI theme
stay apart in dark mode.

The plugin's part: the theme registry model, the palette, the layers model and its compilation into the engine, the
painted previews (computed headless), the legends. The viewer's: the theme picker's tiles, the swatches, the legend
card, the layers list in the Selection tab (views.md).

## Precedents

- **The Mol\* plugin engine's theme registries** (color and size themes with params, `isApplicable`, legends, a
  category; and the per-representation overpaint, transparency, emissive, substance and clipping cells, each holding
  an ordered list of layers over a selection): taken, the registries and the cells as the compiled form. Not taken:
  layers addressed only as bundles of one structure's atoms, written per representation by hand.
- **Design tools' color styles and palettes** (a document palette, swatches from it, a colorblind-safe alternative):
  taken, one palette per document that categorical themes read.
- **CSS's cascade, narrowed**: later layers of a kind win over earlier ones on the same element; kinds are
  independent. Not taken: specificity.

## Decision

### Themes are providers

`plugin.models.themes` (reactive): the composed color and size themes, each a provider from the engine's registries
(built-in and extensions', `engine.registry`), seen through one shape:

```ts
interface ThemeInfo {
  kind: 'color';                     // size layers: an engine addition, deferred (the engine has no size layer)
  name: string; label: string; category: string;      // the picker's groups: Chain and entity, Residue, Atom, Quality, …
  description?: string;
  params(target: ThemeTarget): PD.Params;               // drawn by the one form; provider key `color-theme:<name>`
  applies(target: ThemeTarget): boolean;                // the engine's isApplicable, per structure the target touches
  legend(target: ThemeTarget, values): Legend | undefined;
  needs?: string[];                                     // custom properties it attaches (fetched or computed)
}
```

- **Editor registry keys**: `color-theme:<name>`, `size-theme:<name>` (commands.md, Parameter UI everywhere): a theme may
  bring a quick view (its key params beside its swatch strip) and an editor (a confidence theme's cut-offs over a
  histogram).
- **Applies to**: the picker offers a theme for a target when it applies to every structure the target touches; one
  that applies to some is listed under "Applies to some" with the count, and applying it colors where it applies and
  says what it skipped (EC-310). One that applies to none is not listed (a command naming it fails `unavailable` with
  the reason).
- **Themes that need data** (`needs`: a confidence score, a validation report) attach their custom properties when
  applied (scene-model.md, custom properties); while fetching, the representation keeps its previous colors and the
  row shows a quiet "Loading <theme>" (EC-311); a fetch that fails falls back to the previous theme with the error in
  the result.
- **Lazy extensions' themes** are in their stub (name, label, category, kind) and load on first apply or preview.

### Painted previews

A theme's tile in the picker is painted with the colors it would give **this structure**: a strip of the colors of a
sample of its residues in sequence order, or of its chains for categorical themes.

- **Computed headless**: the theme's color function run over the sample in the plugin (no GPU, no canvas), so a preview
  exists in Node and in a test.
- **Cached** by the structure's version (its data cell's version), the theme's name, its params' hash and the palette:
  a change to any of them invalidates; `config.themes.preview.cacheSize` entries kept, least recent dropped.
- **Bounded**: at most `config.themes.preview.maxElements` sampled; painted in idle time within `config.themes.preview.budgetMs` per
  frame, the tiles filling in as they come (a placeholder strip until then); a theme that needs data shows its
  placeholder with "needs <property>" rather than fetching for a preview (EC-312).

### The data palette

**Decision**: the data palette is part of the document, in the session's `scene` level as `scene.palette`
(resolving the contradiction: features.md F-REPR-6 said "kept in sessions", session.md's levels had no place for it).

- **What it is**: the list of colors categorical themes (chain, entity, polymer, operator, model, and extensions'
  categorical themes) draw from, by name: `default` (Mol\* v6's), `standard` (the earlier Mol\* one), `colorblind`
  (Okabe-Ito), or a custom list.
- **Committed**: `representation.set-palette` is a `commit`: one undo step, every categorical theme on the scene
  re-colored in one patch.
- **New scene**: `config.themes.palette.default`; **a session without one** (and every translated v5 session) opens with
  `standard`, so old figures keep their colors.
- **A theme's own palette param** still wins for that representation (an override, F-LOOK-2's marks).
- **Swatches** (the uniform color picker's row) are the palette's colors followed by `config.themes.swatches.extra`.

### Uniform colors

A uniform color is the `uniform` color theme with a color param, nothing special: it has the swatch row as its quick
view and the picker behind a chevron (F-REPR-3). A color typed as text accepts hex, `rgb()` and the named CSS colors.

### Style layers are nodes over targets

A style layer changes how part of a structure looks without making a component: a color, a transparency, a glow, a
material, a clipping exclusion or a size factor, over a target (F-REPR-5).

```
data
└── structure 1CBS
    ├── components …
    └── looks                         (a plugin node; one per structure, created with the first layer)
        ├── layer #l1  kind: color         target: (ligand)          value: #ff8800
        ├── layer #l2  kind: transparency  target: (not (ligand))    value: 0.5
        └── layer #l3  kind: color         target: (chain A 10-17)   value: clear
```

- **Owned by the plugin** (A1): layers are the plugin's `looks` model, repr-native: `struct:layer` nodes under the
  structure's `looks` node in the session (session.md), never engine transformers; committed, undone, saved and
  addressable like components, and compiled into the engine (below).
- **Targets are queries** (selection.md: `Target`), resolved against the structure; a layer whose target matches
  nothing after a structure change stays, marked "matches nothing", never deleted silently (EC-313).
- **Scope**: by default a layer applies to every representation of the structure; `scope: <component>` narrows it to
  one component's representations.
- **Order and conflicts**: within a kind, later layers win on the elements they share; kinds are independent; a
  `clear` value removes earlier layers of its kind from its target. The list's order is the tree's order; reordering
  is a commit.
- **Compiled into the engine**: per representation in scope and per kind, the plugin writes the engine's layer cell
  (overpaint, transparency, emissive, substance, clipping) with the layers in order, their targets resolved to the
  representation's structure. Compilation touches only the representations whose layers changed; adding a
  representation compiles the existing layers onto it.
- **Undo**: adding, editing, removing, reordering, clearing all are one step each; an inline value drag coalesces at
  release.
- **No size layers in v6**: the engine has overpaint, transparency, emissive, substance, clipping, wiggle and theme
  strength layers, no size; a size layer is an engine addition, deferred (F-REPR-12).
- **Bounds**: `config.themes.layers.maxPerStructure` layers before a warning ("many layers slow updates"); never refused.

### The look's defaults

The scene's look defaults (F-LOOK-1: hydrogens, quality, ignore light, material, solid surface, interior, animation,
clip, interactions) live in `scene.look` (session.md's `scene` level), committed; a representation's own value is an
override read from its params (F-LOOK-2), never stored apart. Wiggle (F-REPR-8) is a look value of a representation
(the engine's wiggle theme), not an animation (canvas.md).

### Presets and themes

A preset's result names themes by name with params (presets.md); a preset's theme params (the global theme, carbon
color, symmetry color, focus theme) are drawn by each theme's provider editor; categorical themes in a preset use
`scene.palette`, never a palette of their own unless the preset says so.

### Dark mode: two themes, kept apart

- **The UI theme** (light, dark, system) is the viewer's preference: panels, rail, cards.
- **The canvas background** is the look (canvas.md), saved in the session: a figure's colors do not change with the
  reader's UI theme. A host may set `config.canvas.background.followUi` (off by default) for an app where the canvas should
  follow.
- **Chrome over the canvas** follows the canvas's luminance, not the UI theme (`@molstar/ui`'s canvas ink).
- **Theme colors never change with dark mode**; legends and swatches draw on a neutral raised surface in both.

### Code mocks

```ts
// Color by a theme: offered only where it applies; one undo step.
await plugin.commands.run('representation.color-by', { target: '(polymer)', theme: 'chain-id' });

// The palette: committed, every categorical theme re-colored at once.
await plugin.commands.run('representation.set-palette', { palette: 'colorblind' });

// A style layer over a target, without a component.
await plugin.commands.run('representation.add-layer', { target: '(ligand)', kind: 'color', value: '#ff8800' });
await plugin.commands.run('representation.add-layer', { target: '(not (ligand))', kind: 'transparency', value: 0.5 });

// Painted previews, headless (a host's own picker).
const strip = await plugin.models.themes.preview('@structure-1', { kind: 'color', name: 'sequence-id' });   // colors
```

## Defaults

- **Color**: representations from presets (presets.md); categorical themes on `scene.palette` = `default` for a new
  scene; uniform color: the palette's first color.
- **The theme picker**: groups by category, tiles painted on this structure, "Applies to some" last; a search on top.
- **The layers list** (Selection tab, views.md): newest last; each row a swatch or kind icon, where, the value in
  words; empty: "No style layers. Color or fade any selection without making a component."

```
┌ Color by ─────────────────────────────┐
│ ⌕ search                              │
│ Chain and entity                      │
│  ▓▓▓▒▒▒░░ Chain ID   ▓▓▓▓▒▒▒ Entity ID│
│ Residue                               │
│  ▓▒░▓▒░▓▒ Residue    ▓▓▓▒▒▒░ Seq. ID  │
│ Quality                               │
│  ░░░░░░░░ Confidence  needs a score   │
│ Applies to some (2)                   │
└───────────────────────────────────────┘
```

**Mock**: `Mocks/Themes` (the picker with painted tiles filling in, a theme needing data, "Applies to some"; the
palette switch re-coloring; the layers list with a layer matching nothing). **Precedent**: design tools' document
palettes and swatches.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `config.themes.palette.default` | `default` | the v6 palette for new scenes | `standard`, `colorblind`, a custom list |
| `config.themes.palette.legacy` | `standard` | sessions without a palette keep their colors | any |
| `config.themes.swatches.extra` | white, light grey, grey, dark grey, black | neutrals beside the palette | a host's list |
| `config.themes.preview.maxElements` | 512 | a strip has a few hundred pixels | any |
| `config.themes.preview.budgetMs` | 4 ms a frame | previews never take a frame | any |
| `config.themes.preview.cacheSize` | 256 | the picker's tiles for a few structures | any |
| `config.themes.layers.maxPerStructure` | 64 (a warning, not a refusal) | compiling many layers slows every update | any |
| `config.canvas.background.followUi` | off | a figure's colors do not depend on the reader's UI | on |

## Rejected alternatives

- **The palette as a preference** (Settings only): the same session would look different on two machines.
- **The palette per theme only**: changing every categorical theme's palette at once would be many edits.
- **Layers as bundles per representation** (the engine's form as the document): layers would break on a structure
  change and could not apply to a representation added later.
- **Layers as components**: a person who wants a site orange does not want a new component in the tree.
- **Previews painted on the GPU**: no preview in Node, and a render per tile.

## Consequences

- session.md: `scene.palette` and `scene.look` in the `scene` level; `struct:layer` nodes under a structure's `looks`
  node in `data` (Edits).
- features.md: F-REPR-6's "kept in sessions" names the level (Edits).
- scene-model.md (being drafted): the `looks` node among a structure's children; custom properties attached by themes.
- selection.md (being drafted): `Target` as the layer's and the theme command's target.
- views.md: the Selection tab's layers list reads `plugin.models.layers`; the theme picker's tiles read the previews.
- commands.md: `representation.color-by`, `representation.set-palette` (commit), `representation.add-layer`,
  `layer-update`, `layer-remove`, `layer-move`, `layer-clear`.
- Tests: every built-in theme's `applies` against fixtures (a theme offered is a theme that colors); the palette
  switch re-colors every categorical representation in one undo step; layers compile to the engine's cells in order and
  a structure change re-resolves them; previews computed in Node and cached by version (a second request computes
  nothing); dark UI leaves the canvas and theme colors unchanged.
- Performance: a preview strip under `config.themes.preview.budgetMs`; compiling 64 layers onto 10 representations of
  4V6X within one frame (heavy-lane bound).
- Edge cases: EC-310 to EC-319 below.

## Edge cases

In [edge-cases.md](edge-cases.md), Themes: EC-310 to EC-319.

## Features

In [features.md](features.md): F-REPR-9 to F-REPR-11, F-LOOK-3.

## Tensions

- **Layers by query vs exact atoms**: a query re-resolves on a structure change, which is what a person means almost
  always; a layer that must stay on exactly those atoms writes an element-level query (selection.md), its cost to
  match after a change.
- **Previews sampled**: a strip of 512 residues of a 50,000-residue structure shows the theme's character, not every
  color; carried.
- **The v6 default palette vs old figures**: new scenes look different from v5; sessions keep theirs (`legacy`).

## Self-check

The claim: the palette is the document's, one per scene. Negated: a person wants two palettes in one scene (chains of
one structure in one palette, another structure in another). The per-theme palette param covers it as an override;
carried.

## In the specs

| Decision | Where |
|---|---|
| Themes as providers, applies-to, needs | plugin › Themes |
| Painted previews, headless and cached | plugin › Themes › Previews |
| The palette in the scene level | plugin › Themes › Palette |
| Layers as nodes, order, compilation | plugin › Themes › Layers |
| Canvas and UI themes apart | viewer › Theming |

## Gate questions

1. **The palette in the session's `scene` level**, `standard` for sessions without one: recommended yes.
2. **Layers as `struct:layer` nodes with query targets**, compiled into the engine's cells: recommended yes.
3. **"Applies to some"** listed and applied where it applies, rather than hidden: recommended yes.
4. **Previews computed headless** (no GPU), sampled and cached: recommended yes.
5. **The canvas background never follows the UI theme by default**: recommended yes.
