# Lane REVIEW-ORDER: a fresh review of ORDER

**Model**: strong. **Base**: `lane/slice-9-order` against `6b6efbc90` (`git diff 6b6efbc90 lane/slice-9-order`).
Read only. Bugs and blocking risks first; nits in one closing line.

**Read**: [order.md](order.md); the diff; `packages/model/_spec/formats.md` §3.

**Items**:

1. **What depends on a site's index**: picks, labels, selections, colours by index, chain runs, residue ranges,
   bonds, the pack's tiles and levels, the dimension estimate, anything stored by site index across a reload; nothing
   left pointing at the old order.
2. **The reorder itself**: within each chain's run only, every column moved together, in place without aliasing.
3. **The mmCIF path**: which models it reorders (particle lists only, never a structure's atoms), and the cost.
4. **The tests**: each fails without its change.

**Where**: `git show`, `git diff`, `grep`; no edit, no tests, no network.

**Report** (under 400 words): findings most severe first (severity, file:line, inputs → wrong output, a fix); then
what is sound.
