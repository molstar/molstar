# Fixes: slice-1's small findings

## Open

- **hover-label's scroll test fails by order** (GROUP's shuffled runs, 2026-11-25, `packages/ui`). `stage/_test/hover-label.test.tsx`
  "is invalidated by a scroll…" fails alone with `--sequence.shuffle --sequence.seed=1795628756335`; red at GROUP's
  base (`c13c7f48c`). A bug in the test's isolation (kind: bug). Done when: green under that seed and three more.
- **chord display follows a global platform** (GROUP's shuffled runs, 2026-11-25, `packages/ui`).
  `commands/_test/items.test.ts` "chord display > follows the platform the host set" depends on the order of the global
  `KeyPlatform.mac`; fails alone with seed 1795628789587; red at the base. The file restores the global it sets (root
  `AGENTS.md`, Tests). Done when: green under that seed and three more.
- **serial-map-cache fails shuffled** (ENGINE's shuffled run, 2026-11-25, `packages/graphics`).
  `packages/graphics/src/theme/_test/serial-map-cache.test.ts` fails under `--sequence.shuffle` on its own file, red at
  the base (graphics untouched by the lane): an order dependence between its tests. Done when: green under four seeds.

## Fixed
