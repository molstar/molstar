## Seq\*: the packages lose the x

- [Breaking] Seq\*'s packages are renamed, before any release: `@molstar/seqx-core`, `-viewer`, `-ext-rondo`,
  `-examples`, `-storybook` and `@molstar/seqx-render-cli` (`cli/seqx-render`, the `seqx-render` binary) are
  `@molstar/seq-core`, `-viewer`, `-ext-rondo`, `-examples`, `-storybook`, `@molstar/seq-render-cli` (`cli/seq-render`,
  `seq-render`). The archive keeps `seqx` (`.seqx`, `archive: 'seqx'`); the pages recording is `seq-pages/1`, the Storybook group is
  `Seq*` (story ids `seq-…`, not `seq-next-…`). See `breaking-v6-changes.md`.
