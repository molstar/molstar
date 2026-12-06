# Domain words: `@molstar/ui` says nothing an app owns; an app gives its icons and words to the shared parts

## Intent

An app composes the shared UI and gives it what is the app's: its icons, its words. `@molstar/ui` draws, keys and
lays out; it names no structure, residue, saccharide or file format of one domain. A third app with another domain (a
microscope's, a genome's) composes the same parts without carrying another app's glyphs or capitals. Today four parts
carry structural biology: 17 molecular glyphs in `Icon`'s names (`icon/molecular.ts`), SNFG's saccharide symbols
(`icon/snfg.ts`'s `SnfgGlyph`), the label rule's domain words (`forms/labels.ts`: `pdb`, `cif`, `nmr`, `em`, `rmsd`,
`sasa`, `dna`, `rna` in capitals, `PDBe`, `3-10`), and the stage's stand-in canvas for stories and tests (a three-chain
assembly whose hover reads residues).

## Precedents

- VS Code's codicons and contributed icons: taken, the shell's icon set is generic and an extension contributes named
  icons it then refers to by id; not taken, a contribution point in a manifest (an app here registers in code).
- Lucide itself: taken, a generic set with no domain glyph; an app adds its own on the same grid.
- Material's `MatIconRegistry`: taken, named SVG icons registered once and used by name; not taken, fetching icons by
  URL.

## Decision

### W1. An app's named glyphs, registered

- `@molstar/ui`'s `Icon` resolves Lucide's names, the library's own mark (`molstar`, the rail's default, the wordmark's
  shape: Mol\*'s brand, not a domain's), and names an app registered: `registerIcons(glyphs: Record<string,
  IconGlyph>)`, once at the app's composition, a name taken twice warned and the first kept. `IconName` widens by an
  interface the app augments (`interface AppIconNames { cartoon: true }`), so a registered name type-checks and a
  misspelt one does not.
- The 16 molecular glyphs (all of `molecular.ts` but `molstar`) move to Struct\*'s plugin (`features/look/icons.ts` or
  where its spec puts them: the plugin's commands carry icon names, so the headless part registers them), drawn to the
  same rules (styles › 4.1, kept as the rule for any app glyph); the viewer registers them at start. A name not
  registered draws Lucide's `circle-help` and warns once.
- Why a registry, not markup at every site: commands, menus and toolbars carry icon names as data (a command's
  `icon`), and 40-odd sites in Struct\* name a glyph; a name keeps them readable and serializable.

### W2. SNFG's symbols in the app

- `SnfgGlyph` and its shapes move to Struct\*'s viewer (its one caller, the scene's sugar rows), with their tests and
  the styles spec's SNFG paragraph (to the viewer's spec). `@molstar/ui` keeps the rule they follow (an inline glyph
  sized as an icon, styles › 4.1).

### W3. The label rule's words from the app

- `nameToLabel` keeps its rule and the words of the web and of drawing (`ui`, `id`, `url`, `fps`, `gpu`, `rgb`, `png`,
  `svg`, `2d`, `3d`, `WebGL`, `WebGPU`, `XR`, and graphics' own `ssao`, `wboit`, `dpoit`, `lod`, `Hi-Z`: the library
  under every app draws with them).
- A domain's words come from the app: `addLabelWords({ initialisms?: string[]; spelled?: Record<string, string> })`,
  once at composition; Struct\* adds `pdb`, `cif`, `nmr`, `em`, `rmsd`, `sasa`, `dna`, `rna`, `PDBe`, `3-10`. Seq\* adds
  what it shows. A word added twice is kept once.
- Why not per form: `nameToLabel` runs in the forms, the params rows, the command sentences and Struct\*'s own words;
  a word passed to each would be passed forty times and missed once.

### W4. The stage's stand-in in generic words

- `StagePlaceholder` (stories and tests only, unpublished) draws a cloud of shaded spheres in three groups, as now, and
  its hover reads "Item 12 · Group B" (`structureLines` → `standInLines`); its comments and the stage spec's row say
  "a stand-in scene". The look stays (a canvas-like busy picture is what the stories need).

### W5. Fixtures

- The tests' and stories' domain fixtures (about 1430 lines) are rewritten in generic words in the files W1–W4 touch;
  the rest when next touched (the authors, slice-4's GATE 2). A test about a domain behaviour moves with the part to
  the app.

## Defaults

Nothing new is drawn: the glyphs, symbols and labels look as before in Struct\*'s viewer; a story of `@molstar/ui`
shows Lucide's icons where it showed a molecular glyph, and the stand-in's hover reads generic words.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `registerIcons(glyphs)` | none registered | an app's glyphs are the app's | markup at every site (rejected, W1) |
| `addLabelWords({ initialisms, spelled })` | the web's and drawing's words | a domain's capitals are the domain's | a `labelWords` prop on each form (rejected, W3) |

## Rejected alternatives

- A shared `@molstar/molecular-ui` package for the glyphs, SNFG and words: one app uses them today (the model-archive
  extension only cites the drawing rules); a package for one consumer is a move without a second user. Revisit when a
  second app (Seq\*, a MolViewSpec UI) needs the glyphs.
- Keeping the glyphs and words with a comment: the package's invariant (no app word) would hold only by exception, and
  the third app pays for them in every bundle.

## Consequences

- `@molstar/ui`'s first load and `headless models` lose the glyphs' markup (about 4 kB minified, to measure); Struct\*'s
  plugin gains them.
- Struct\* registers its icons and words at composition, before its first view draws: its tests' setup too
  (`testing-canvas.ts` or the viewer's test setup); a test file that registers restores (files share their worker's
  registry: `vitest.setup.ts`'s rule).
- The styles spec's §4.1 rule for molecular glyphs becomes the rule for an app's glyphs; its SNFG paragraph moves to
  Struct\*'s viewer spec.
- The model-archive extension's glyph comment cites Struct\*'s icons file for the rules.
- Edge cases: an app that never registers draws `circle-help` for an unknown name (warned once); two apps on one page
  registering the same name keep the first (warned).

## Tensions

- A registry is module state the tests share: settled by registering in each app's test setup and restoring in a file
  that adds its own; carried as a tension against the package's "no global state" leaning (the keymap's registry is the
  precedent).
- Graphics' words stay in `@molstar/ui` (`ssao`, `wboit`): the forms draw graphics' params for every app; if a non-Mol\*
  renderer composes the UI, they move the same way.

## Self-check

- Claim: after W1–W5, `@molstar/ui` carries no app's word. Negated: an app's word is still needed by the package
  itself (a default it shows unasked). Searched: the rail's default icon is the library's mark (kept, W1); no default
  label names a domain after W3. Built when MOVES lands; the search (`rg -i 'residue|atom|chain|ligand|pdb|snfg'
  packages/ui/src`, less the fixtures W5 leaves) its proof.

## In the specs

| Decision | Where |
|---|---|
| W1 an app's named glyphs, registered | styles › 4.1 Icon sizing |
| W2 SNFG's symbols in the app | design-only: a move of a part to its one caller, its rule kept in styles › 4.1 |
| W3 the label rule's words from the app | styles › 2. Type |
| W4 the stage's stand-in in generic words | stage › 6 |
| W5 fixtures | design-only: an edit of tests and stories, no decision |
