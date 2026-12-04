# Lane SEQ: the sequence feature, SeqViewSpec, Seq\*'s headless subpath exports

**Model**: strong (two packages' boundary and one history stack). **Base**: `struct-viewer` (`git reset --hard
struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/seq`. Starts after DATA's merge. Beside you: VOLPART, CMD.

**Why**: stage B, wave 5 ([plan](../plan.md)); [formats.md](../../../design/formats.md) (SeqViewSpec and the sequence
link), [packages.md](../../../design/packages.md) (Layers: seqx-viewer's headless modules through subpath exports;
Tensions). Rows F-SEQ-\*, F-LOAD-8, F-HIST-2, plugin part.

**Read first**: formats.md (SeqViewSpec and the sequence link; Consequences); packages.md (Layers, Enforcing the layers,
Tensions); [commands.md](../../../design/commands.md) (History: Seq\* edits join the stack as participants); Seq\*'s
`packages/seq/viewer` and its `_spec` (the spec model, the ports, the structure link `StructureSide`, `createSeqViewer`
with no target); the code mocks `code/api/models.ts` (sequence).

**Items**, a commit at each:

1. **Seq\*'s headless subpath exports** in `@molstar/seqx-viewer`: the spec model, the ports, the structure link,
   headless `createSeqViewer`; never its views. Proof: an import test from the plugin; Seq\*'s spec section.
2. **The lazy `sequence` feature** and the structure adapter; the link with 3D both ways; the link's table built once
   per structure; `config.sequence.syncLimits.residues` (50,000) measured. Proof: `features/sequence/_test/`.
3. **SeqViewSpec loading** (`data.load-svs`), structures an archive carries opened as files. Proof: tests.
4. **One stack**: Seq\*'s edits as history participants. Proof: "a Seq\* edit undone by `history.undo`".
5. **Spec sections**: formats' sequence rows in the plugin `_spec`. Proof: the sections.

**How**: no path into Seq\*'s `src` (the root rule); the plugin imports only the subpath exports (`biome.json`'s rule,
in your report); the views stay Seq\*'s; Seq\*'s own scaffold is another's: a change to its API is named in your report;
`node packages/seq/_measure/sizes.mjs` stays green.

**Where**: a worktree on `struct/seq`. Touches `packages/seq/viewer/**` (the subpath exports only),
`src/features/sequence/`. Hot files never touched (seqx-viewer's exports map: in your report). Never touch the network.

**Checks**: `pnpm test:unit packages/struct/plugin packages/seq`; `node packages/seq/_measure/sizes.mjs`; `npx tsc -b`;
`pnpm lint`; `pnpm format:check`; `pnpm check:workspace`; `node packages/struct/_measure/sizes.mjs`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 500 words): commits; each item with its proof; checks; the numbers; hot-file lines; Seq\*'s API
changes; drift and followups.
