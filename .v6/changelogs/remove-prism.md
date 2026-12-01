## Struct\*: Prism, the AI assistant and the first Seq\* removed

- [Breaking] Prism (`@molstar/prism-*`, the `apps/prism-viewer` app at `prism/`, `examples/minimal-prism-viewer`), its
  AI assistant (`@molstar/ai`, `pnpm test:live`) and the first Seq\* (`@molstar/seq-core`, `-viewer`, `-nightingale`,
  `-scripts`, `-storybook`) are removed, with the extensions' Prism entries (`./prism-viewer*`, `./prism-panel`, Model
  Archive's `./pae/ui` and `./pae/plot`). The Struct\* viewer (`apps/struct-viewer`, `struct/` on the deploy) replaces
  Prism; the draft's and the pending entries' Prism, assistant and Seq\* sections describe what is gone.
- The bond providers example (`examples/bond-providers`) runs on two Struct\* viewers, its loads and removals an
  extension's commands, cameras linked; the MolViewSpec stories example's stories show in Struct\*'s Storybook
  (Struct\* › Viewer › MolViewSpec stories).
