# Lane FIXES: the selection says where; its clear icon; the queries back

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (the worktree made at this brief's commit or
later; `git log --oneline -1` shows it; stop otherwise). Branch `ui/fixes`. Alone in the slice.

**Why**: the authors at slice-6's GATE 1, in Struct\*'s viewer: "this "16 residues" .. it would be useful to know the
range"; "should "Clear selection" be other icon than "X"? i think it's quite confusing"; "we have lost the "selection
queries" from the V5 UI". Decided: the ranges, then the count; `square-dashed-x` for Clear; a "Queries" button at the
top of the Selection tab opening the command menu on the queries.

**Read first**: Struct\*'s viewer spec › Selection (the bar, the panel, the hover card), `views/selection/`
(`selection-model.ts`'s words, `selection-bar.ts`, `selection-bar-view.tsx`, `selection-view.tsx`), the hover card's
words (search "residues" in the viewer and the plugin's hover feature); the plugin's `commands/menu-selection.ts` (the
Select group, its shared Mode, By chain, By entity), `selection/keywords.ts` (the keyword registry, the extensions'
`targets.keywords`); v5's selection queries for what they offered (`packages/plugin/core`: search
`StructureSelectionQueries`, its categories and the amino acids, nucleotides and element lists), read as a source.

**Items**, each with a test that fails on its parent:

1. **The selection says where**: its words are the ranges, then the count: "A 23–38 · 16 residues"; several ranges
   "A 23–38, 52–60 · B 7 · 26 residues", the first three ranges then "+4 more"; one residue "ALA 23 A (8 atoms)"; a
   ligand or a non-polymer residue by its name and number ("HEM 501 A"); atoms of one residue "ALA 23 A · 3 atoms".
   Author numbering and chain ids (with insertion codes), as the sequence shows them; several structures each named
   (the panel's line per structure as now). Everywhere the selection's count is said: the hover card's title, the
   selection bar, the Selection panel's line, the status words (a search). One function for the words, in the plugin
   or the viewer (your read: where the hover and the selection share it), with tests over the shapes above and a
   selection of 10 000 residues (its cost bounded: a quick-lane test under a second, or the words built lazily from
   the loci's ranges).
2. **Clear selection's icon** `square-dashed-x` (Lucide) wherever the selection is cleared (the bar, the panel, the
   selection's menu, the command's own icon); its name unchanged ("Clear the selection" or as it is); a close stays `x`.
3. **The queries back**: the Select group in the command menu holds v5's queries by category, each running
   `selection.set` with the group's shared Mode: the keyword registry's queries by kind (polymer, protein, nucleic,
   water, ion, ligand, lipid, branched, coarse; secondary structure; backbone, side chains, trace; rings, aromatic
   rings; bridges), Amino acid, Nucleotide, Element (the elements present, or the common ones: your read), Manipulate
   (surroundings, complement, whole residues, bonded: the ones v5 had that the registry has), and the extensions'
   keywords under their own heading. A query naming what the structure lacks is shown disabled with why, or counted
   (as By chain counts: your read). A "Queries" button at the top of the Selection tab (its header) opens the command
   menu on the Select group (`view.open-commands` with its group). The viewer spec says the button and the groups;
   the plugin spec the generated commands.

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\*, Seq\* and the
extensions) and what changes there, the app's tests on the real part; a file grown past 800 lines is a question in the
report; headers on new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal
<david.sehnal@gmail.com>` added after the existing authors); every rule in its package's `_spec` in the same commit. A
public API change beyond the brief is a question, not a change (ui, Struct\* and Seq\* are unreleased: no shims, no
breaking entries). A size budget is never met by loading late a control's name, the focus's place or what a key does.

**Where**: a worktree on `ui/fixes` (`.claude/worktrees/ui-fixes`). Touches Struct\*'s plugin (`commands/menu-selection.ts`
and a module beside it, the selection's words if they land there) and viewer (`views/selection/`, the hover card's
words, their specs and tests), and ui only if a part needs a generic option (name it). Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report),
`scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder
`scratchpad/fixes-lane/`, never another's. Write only in your worktree. Never touch the network. Never start
Storybook, a dev server or any server. Never use `git stash`. Never merge another branch into yours. Code, comments,
tests and specs never cite the scaffold (no `.scaffolds/` path, no design file or item names, no lane or slice names).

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

(`pnpm -C packages/struct/plugin size`'s `engine, default` row fails on the base, 1402.1 against 1393: report it, it is
not yours.)

**Commit as you go**: one commit an item (`git commit -- <paths>`), messages `Struct*: …` (`@molstar/ui: …` for ui), the trailer
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` in its own paragraph at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 450 words): commits; each item with its proof and how its test failed on the parent; each check with
its exit code and test count; every size and perf row; every composition site of a changed part and what changes there;
export entries needed; the changelog text.
