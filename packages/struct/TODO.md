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
  emits it (a state trigger on `scene` until then); EC-390 for keys (a key naming a command the composition lacks) with
  `core.behavior.keys`; a lazy part's behavior overrides are checked against its stub but not applied (no lazy load yet:
  applied when the extension host loads it); the code mocks' `config.scene.switch.focus`, `properties.autoAttach` and
  `config.persist.restore.enabled` removed, `plugin.behaviors`'s `reset` worded as the person's layer forgotten,
  `@molstar/ui`'s group `scope` (the mock lane).
- **Hover and events followups (HOVER)**: `plugin.events.session` and `.snapshot` emitted by their areas; `models.drag`
  and `models.input` (the drag in progress, the modifiers held); a particle's hover (`HoverState.particle`,
  `particleLine`); the canvas's click slop is the engine's input observer's (4 px, fixed: an engine change makes it
  `config.interaction.clickSlopPx`); the engine's rxjs on the hover path (its subject's `next` 248 B, the bridge's
  delivery 40 B a move: the rxjs lane); `config.events.doubleClick: 'wait'` times with the host's timer, not the clock
  port; the code mocks' `HoverState.lines`, `LabelProvider.core`, `LabelContext.loci` and `HighlightMark` (the mock
  lane).
