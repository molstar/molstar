# Lane SEQCMD: Seq\*'s keys and commands, by weight

**Size**: normal. **Base**: the head the orchestrator gives (SEQDOM merged), on `upstream/seqcmd`, in a worktree of its own.

**Goal**: Seq\* takes from the library's commands what earns its weight, and no more.

**Read first**: `independent.md`, "Commands"; `commands/_spec`; Seq\*'s `_spec/commands.md`, `commands.ts`, `keys.ts`, `bindings.ts`;
`reports/ui-b`, what it says of Seq\*.

**First, a measurement, and nothing else**: a page with `@molstar/seq-viewer` alone, minified and gzipped, as it is; with
`CommandManager` and without a menu; with only `keys`, `keymap` and `effect`. Then:

- **At most 5 % more, gzipped, for the manager**: Seq\*'s actions are commands of the library. Their ids, arguments and change
  kinds (`CommandChangeKinds`) hold; the change kind is read from `effect` where the two say the same.
- **More**: only `keys`, `keymap` and `effect` replace Seq\*'s own parser, table and formatter of keys, by their files.
- **Where even that gains nothing** (fewer than 100 lines gone): the lane ends with its numbers and changes no code.

Continuous moves (`MethodActions`) are never commands. `bindings` as a person's spec writes them stay valid, each default key held
by a test before the change.

**Files**: `packages/seq/viewer/src/{commands,keys,bindings}.ts` and their callers. The library's `commands/` only where a general
fault shows.
**Checks**: touched tests; `check edit` for seq (and struct, which embeds the viewer); by script: every default key in one story and
in Struct\*'s band. **Rules**: the loop, Always.
**Report**, under 200 words: the three weights, the way taken, lines gone, the changelog text.
