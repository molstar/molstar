# Findings: guides for agents

## Questions for Gate 1

1. **What the `molstar` package holds in v6.** Direction from the author (2026-12-24): "the molstar one should be the CDN friendly one,
   including with "Agentic use". and prolly something that doesn't break the API for people who import molstar@latest from the CDN". So:
   built files only, no dependencies, no `exports` map (every path stays reachable); all of 5.x's `build/` paths and the `molstar` global kept,
   checked against 5.x's file list and by pages written for 5.x; new files beside them for the simple call, an ES module and a script; the
   guide as a text file in the same package, so it has an address at each version. The npm way to compose is `@molstar/*`. Decided by
   the author the same day: the simple call ships as an ES module **and** a plain script with a global, from one source; the classic script may
   start on WebGPU where supported, WebGL2 the fallback (WALK-1, the false triangles of surfaces on WebGPU, is therefore fixed before v6 is
   `latest`). Open: the new files' names; workers and chunks from another origin; a page opened from disk.
2. **The classic viewer in the guides.** Recommended: named once, for apps that have it; every guide is Struct\*'s and Seq\*'s.

## Known from elsewhere (2026-12-24)

- Next.js ships its docs in the package (`dist/docs`), matching the installed version; its project template writes the pointer to them.
- TanStack Intent has libraries ship `skills/<name>/SKILL.md` in the package, with a validator. No standard exists; plain files read by any
  agent do not depend on one winning.
- Some agents load an `AGENTS.md` they meet inside a dependency by themselves. Ours is therefore not named so: a guide is opened because it is
  wanted.

## What code that uses Mol\* does (from memory of public code, no counts; to be checked by TASKS)

- Turns the UI off first (`layoutShowControls: false` and a row like it), then loads one structure: the canvas alone is the common wish.
- The same chain copied everywhere: download, parse the trajectory, apply the preset. Then a residue range colored, highlighted or focused, by
  building a MolScript query and turning it into a loci: the step most often wrong, `auth` and `label` numbers mixed.
- Per-residue values (conservation, confidence, variants) as a color: wanted often, a whole theme provider today.
- Hover and click unpacked by hand to a chain and a residue number, to link a table, a plot or a sequence.
- In React: a double mount, a dispose during a load, two loads racing when a prop changes, no server rendering.
- Agents invent method names, mix versions, and turn to libraries whose selection is a plain object (`{ chain: 'A', resi: 10 }`).

Proposed from it: one call of plain data for the common case (what, how it looks, what to mark, what happens on a click), given again to update;
residues as plain data in and out, the numbering named. Its vocabulary is MolViewSpec's where that has a word: no third language.

## The CDN today (jsDelivr's and npm's public counts, the month to 2026-12-23)

- 569,000 requests on jsDelivr; 510,000 npm downloads. By version: 5.13.1 182,000, 5.5.0 91,000, 4.3.0 53,000, 5.14.0 (new) 26,000.
- Of 5.14.0's requests 89% are `build/viewer/molstar.js` and `molstar.css`; no `lib/` file has more than 36.
- 5.14.0's `build/` has 27 files; v6's has all but the four source maps.

## Selecting in words: PyMOL's (the author, 2026-12-24)

"we just allow pymol selections -- which we already sort of do; but make it really easy to use for agents with docs". No dialect of our own.
Struct\*'s commands take the bare text today (`chain A and resi 45-60`), PyMOL the default. 101 selections tried on 1CBS:

- **Right**: chains, residues and ranges, names, `ss`, `and`/`or`/`not`, `byres`, the macros (`A/45/CA`), `organic`, `solvent`, `backbone`, `b > 30`.
- **Silently wrong**: `within`, `around`, `near_to`, `beyond` measure too far: `all within 5 of organic` gives 175 atoms, 98 are within 5 Å (counted
  by hand; `expand` gives 98). The model's `filters.within` adds the atom's radius always, its symbol's text says 0 unless asked, and
  `atom-radius` is not read without a `min-radius`. MolScript's `within` too; the file is 5.x's.
- **Refused, and an agent writes them**: `elem C+N`, `symbol C+N` and `e. C`; wildcards (`name C*`); an object by its entry (`1cbs and chain A`);
  an insertion code (`resi 45A`); `bychain`, `bymol`, `first`, `last`, `metals`, `donors`, `acceptors`, `pepseq`.
- **Nothing, with no hint**: `resn lys` and `name "CA"`.
- A text that starts with a parenthesis is read as MolScript: `(chain A and resi 45) or (resn REA)` is refused.
- The errors do not teach: a comma says "expected EOF"; `{ chain: 'A' }` as a target says "Cannot use 'in' operator…".

## The languages (the author, 2026-12-24)

- "let's bring in chimerax as another scripting language alongside pymol and vmd in the extension"
- "then we can allow people to just import molstar from the CDN and load stuff as if they used chimerax or pymol in it"
- "write docs for all of this in the apps/docs for v6 too"
- "if there is a pymol or chimerax or vmd functionality missing, the agent using molstar (or the other packages) should be able to easily extend it"
- "the main molstar package should offer CDN usage for seq\* as well for people who want to show sequences"

## Demos (the author, 2026-12-24)

"when we do demos like this 'for real' (in the implementation phase), we should make it look ACTUALLY good, like a real app someone would actually build." Said of `struct-own-look`: a
page whose text is about its theme, with every panel of the viewer. A demo is also what an agent copies.

The first of them (the author, the same day): "let's make this a 'teaching app' (that teaches a particular set of principles, maybe even with some lightweight 'exam'), and there will be docs
alongside this with prompts that built it!" The prompts are the ones really used, on the packages as published; so the app is an example, a page of the docs and a task of the runs at once.
