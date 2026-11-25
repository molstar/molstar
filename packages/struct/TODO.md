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
- **Behaviors followups (BEHAVIORS-CODE)**: `scene.behavior.properties-on-load` moves to the `loaded` event when DATA
  emits it (a state trigger on `scene` until then); EC-390 (a binding or a key naming a command the composition lacks)
  with the bindings and keys behaviors (HOVER); a lazy part's behavior overrides are checked against its stub but not
  applied (no lazy load yet: applied when the extension host loads it); the code mocks' `config.scene.switch.focus`,
  `properties.autoAttach` and `config.persist.restore.enabled` removed, `plugin.behaviors`'s `reset` worded as the
  person's layer forgotten, `@molstar/ui`'s group `scope` (the mock lane).
- **Canvas followups (CANVAS)**: `config.camera.framePadding` declared, not applied (the engine's reset frames the
  visible sphere; a padded frame needs the sphere first); the camera model allocates a state per moved frame (the 0 B
  per-frame guard needs a mutable mirror); an image waits for a lost context's restore
  (`config.canvas.contextRestoreTimeoutMs`); the device's backend, power preference, XR, frame-rate cap and drawing
  while hidden applied by the viewer; animations as providers on the clock port (the animation slice); the PNG encoder
  (`features/export/png.ts`) is generic: a candidate for `@molstar/core` with a test; the 4V6X fixture for the heavy
  export bounds (`data/examples/4v6x.cif`, a recorded fixture: the author's word before the fetch).
