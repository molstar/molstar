# Lane MOVES: the domain words carried out

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/moves`. Beside you: CANVAS (`ui/canvas`:
Struct\*'s canvas feature, `spec.ts`, `views/looks/`, `views/settings/`, the app), CROP (`ui/crop`: Struct\*'s export,
the video's `struct/run.ts`) and later ROWS (`ui/rows`: Struct\*'s `spec.ts` Other rows, `scene-other-rows.tsx`,
`commands.ts`, `views.tsx`, the model-archive and command-language extensions' viewer parts); you never edit their
files beyond an icon import or a word they hold (say each such line in the report: the orchestrator merges around it).

**Why**: the design [domain-words](../../../design/domain-words.md) (W1–W5), agreed by the authors at GATE 1
(2026-12-07, "agreed, as recommended"). `@molstar/ui` says nothing an app owns: an app gives its icons and words to
the shared parts.

**Read first**: the design, all of it; ui's styles spec (§2 Type, §4.1 Icon sizing), `components/icon/` (`icon.tsx`,
`molecular.ts`, `snfg.ts`, the icon script `scripts/icons.mjs` if it generates names), `forms/labels.ts`
(`nameToLabel`), `stage/placeholders.tsx` and the stage spec § 6; Struct\*'s plugin and viewer specs (where the plugin
keeps its look, the scene's sugar rows), every caller of a molecular glyph name, `SnfgGlyph`, `nameToLabel`'s domain
words (search the workspace); `vitest.setup.ts` (files share their worker's registry).

**Items**, each with a test that fails on its parent (a move: the moved tests pass in their new home and the old
home's tests that pinned the domain go):

1. **W1, `registerIcons`**: ui's `Icon` resolves Lucide's names, `molstar` and names an app registered
   (`registerIcons(glyphs: Record<string, IconGlyph>)`, a name taken twice warned and the first kept; `IconName` widened
   by an interface the app augments, `AppIconNames`); a name not registered draws `circle-help` and warns once. The 16
   molecular glyphs (all of `molecular.ts` but `molstar`) move to Struct\*'s plugin (where its spec puts the look's
   parts), drawn to styles § 4.1, kept as the rule for any app glyph; the plugin registers them where its commands'
   icon names are first read (the headless part: a headless test of a command's icon); the viewer's and the plugin's
   test setups register too, a file that registers more restores. Every caller type-checks by the augmentation.
2. **W2, SNFG in the app**: `SnfgGlyph` and its shapes move to Struct\*'s viewer (its one caller, the scene's sugar
   rows), with their tests; the styles spec's SNFG paragraph moves to the viewer's spec; ui keeps the rule (an inline
   glyph sized as an icon, § 4.1).
3. **W3, `addLabelWords`**: `nameToLabel` keeps its rule and the words of the web and of drawing (`ui`, `id`, `url`,
   `fps`, `gpu`, `rgb`, `png`, `svg`, `2d`, `3d`, `WebGL`, `WebGPU`, `XR`, `ssao`, `wboit`, `dpoit`, `lod`, `Hi-Z`); a
   domain's come from the app, `addLabelWords({ initialisms?, spelled? })`, once at composition (a word added twice
   kept once); Struct\* adds `pdb`, `cif`, `nmr`, `em`, `rmsd`, `sasa`, `dna`, `rna`, `PDBe`, `3-10`; Seq\* adds what it
   shows (search its labels). Tests: ui's labels without a domain word; Struct\*'s with them.
4. **W4, the stand-in in generic words**: `StagePlaceholder` (stories and tests only, unpublished) draws as now, its
   hover reading "Item 12 · Group B" (`structureLines` → `standInLines`), its comments and the stage spec's row "a
   stand-in scene".
5. **W5, fixtures**: the tests' and stories' domain fixtures in the files items 1–4 touch, in generic words; a test
   about a domain behaviour moves with the part to the app.
6. **The proof**: `rg -i 'residue|atom|chain|ligand|pdb|snfg|saccharide|nucleotide' packages/ui/src` lists only the
   fixtures W5 leaves (name each) and nothing in a shipped source; the model-archive extension's glyph comment cites
   Struct\*'s icons file for the rules.

**How**: no app word in `packages/ui` (the test of a name is a third app with another domain); every class defined
(styles § 9); a change to what an app draws lists every composition site (Struct\*, Seq\*, the extensions, the apps,
Storybook's stories) and what changes there: nothing drawn changes (the design's Defaults), so a story of ui showing a
molecular glyph shows a Lucide icon and Struct\*'s look is unchanged (its tests on the real parts); a file grown past
800 lines is a question in the report; headers on new and modified files (the Mol\* header, the year range ending 2026,
`@author David Sehnal <david.sehnal@gmail.com>` added after the existing authors); every rule in its package's `_spec`
in the same commit (the design's "In the specs" table). ui, Struct\* and Seq\* are unreleased: no shims, no breaking
entries. A size budget is never met by loading late a control's name, the focus's place or what a key does; measure
ui's first load and headless models (the design expects them to shrink, about 4 kB) and Struct\*'s plugin.

**Where**: a worktree on `ui/moves` (`.claude/worktrees/ui-moves`). Touches `packages/ui/src/components/icon/`,
`forms/labels.ts`, `stage/placeholders.tsx` and their specs, stories and tests; Struct\*'s plugin and viewer where the
glyphs, SNFG and words land and their callers' imports; Seq\*'s composition (its words); the extensions' icon imports
and the model-archive comment. Hot files never staged: `pnpm-lock.yaml`, every `package.json` (name the export entries
to add or remove in the report: `components/icon/molecular`, `components/icon/snfg` and the new homes),
`scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder
`scratchpad/moves-lane/`, never another's. Write only in your worktree. Never touch the network. Never start
Storybook, a dev server or any server. Never use `git stash`. Never merge another branch into yours. Code, comments,
tests and specs never cite the scaffold (no `.scaffolds/` path, no design file or item names like "W1", no lane or
slice names).

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start; every perf or size row past its baseline named in the report:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq packages/extensions
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
pnpm -C packages/ui styles:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
node scripts/workspace/check.mjs
pnpm -C packages/ui test:perf
pnpm -C packages/ui size
pnpm -C packages/struct/plugin size
```

(`pnpm -C packages/struct/plugin size`'s `engine, default` row fails on the base, 1402.1 against 1393: report it.
`check.mjs` may fail only on the export entries you name for the orchestrator.)

**Commit as you go**: one commit an item (`git commit -- <paths>`), messages `@molstar/ui: …` (`Struct*: …`,
`Seq*: …` for theirs), the trailer `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` in its own paragraph at
the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 500 words): commits; each item with its proof; the search's output; every caller moved, by package;
each check with its exit code and test count; every size row (ui's first load, headless models, Struct\*'s plugin);
export entries to add and remove; lines in other lanes' files; the changelog text.
