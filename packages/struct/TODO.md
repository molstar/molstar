# Struct\*: open items

- **Run ids in `plugin.events.command`** (HOVER, slice-1): a group's inner runs report their own run ids until
  `@molstar/ui`'s `CommandRun` has a parent link (slice-2).
- **`@molstar/ui`'s `LogEntry` gains `code`, `context`, `action`, `count`**: then the plugin's extras map goes
  (slice-2).
- **`struct.command.confirm-required`** back in the catalog once a destructive command raises it.
- **Per-args `coalesce` keys** (`representation.update`: one undo step per ref and path).
- **`@molstar/seqx-viewer` headless subpaths** allowed by the plugin's layer rule when SEQ adds them.
- **`@molstar/ui`'s commands pull 72 kB of `@molstar/core`** (linear algebra, color, zip) through `param-definition`: a
  lighter import path in core, a slice-2 lane with its own measurement (slice-1's GATE 1).
- **Selection followups (SEL)**: EC-261 (a hash-mismatched bundle in a measurement cell) first, then EC-277 (off-frame
  resolution with a task) and EC-272 (naming the extension); the focus surroundings drawn; a dev-mode assertion that the
  engine's selection matches the model; faster slow keywords (ligand, backbone, sidechain: precomputed per-residue flags
  need an engine change); ambiguity's `allowed` at the outcome's top level (a `CommandRefusal` field in ui).
- **Behaviors followups (BEHAVIORS-CODE)**: EC-390 (a binding or a key naming a command the composition lacks) with the
  bindings and keys behaviors (HOVER); a lazy part's behavior overrides are checked against its stub but not applied (no
  lazy load yet: applied when the extension host loads it); the code mocks' `config.scene.switch.focus`,
  `properties.autoAttach` and `config.persist.restore.enabled` removed, `plugin.behaviors`'s `reset` worded as the
  person's layer forgotten, `@molstar/ui`'s group `scope` (the mock lane).
- **Loading followups (DATA)**: the engine's other hierarchy presets (unit cell, supercell, crystal contacts) at load; a
  load's `label` names the data cell, not the structure; AlphaFold DB by its API (the `afdb` template is pinned to
  `F1-model_v4`: a new version or fragment does not load); the MolViewSpec runtime's own chunk pulls shared modules'
  exports into the minimal entry (esbuild's splitting, about 4.5 kB gzipped: the minimal +123.0 kB over a +120 kB
  bound); a lazy part's formats marked `loaded` by the extension host (`FormatRegistry.markLoaded`).
