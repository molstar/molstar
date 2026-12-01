## Struct\*: Prism, the AI assistant and the first Seq\* removed

- [Breaking] Prism (`@molstar/prism-*`, the `apps/prism-viewer` app at `prism/`, `examples/minimal-prism-viewer`), its
  AI assistant (`@molstar/ai`, `pnpm test:live`) and the first Seq\* (`@molstar/seq-core`, `-viewer`, `-nightingale`,
  `-scripts`, `-storybook`) are removed, with the extensions' Prism entries (`./prism-viewer` of nine extensions and
  the modules only it used; see `breaking-v6-changes.md`). The Struct\* viewer (`apps/struct-viewer`, `struct/` on the
  deploy) replaces Prism.
- For the reconcile: `.v6/plans/changelog.md` still has its Prism, assistant and first Seq\* sections (a branch never
  edits it); they describe what this removes and go when this entry is folded in. The pending entries only about Prism
  were deleted here, the mixed ones lost their Prism parts.
- The bond providers example (`examples/bond-providers`) runs on two Struct\* viewers, its loads and removals an
  extension's commands, cameras linked; the MolViewSpec stories example's stories show in Struct\*'s Storybook
  (Struct\* › Viewer › MolViewSpec stories).
