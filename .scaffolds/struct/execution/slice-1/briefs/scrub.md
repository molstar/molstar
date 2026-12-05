# Lane SCRUB: the playback bar (design and `@molstar/ui` component)

**Model**: strong (a design and a shared control). **Base**: the head the launch names, in the worktree the
orchestrator made. Branch `struct/scrub`.

**Why**: the author (2026-11-26): "we will also need control that allows scrubbing the current "snapshot animation"
for the stories … we should even have controls for this packages/ui. we should iterate on how this looks etc and where
it's placed in this new viewer using our ux principles." The MVS stories example's bar (the author's screenshot): play,
previous, next | a loop toggle, a scrubber, replay.

**Read first**: `ux-principles.md` (the interaction matrix, motion, §6 tooltips, §10 easing), `visual-language.md`,
`views.md` (Trajectory bar F-TRAJ-3; the frame rows of structures and particles: one control serves all three),
`markdown.md` (the snapshot commands), the plugin's snapshots feature (`snapshot.play`, `stop`, `seek`,
`play-transition`, `models.snapshots`), `@molstar/ui`'s components and their `_spec`.

**Items**:
1. **The design**: one playback bar for a snapshot animation, a trajectory and particle frames: its parts, states
   (idle, playing, at the end, looping, no animation), keys, the scrubber's gestures (drag, click, arrows; fraction
   for long sequences), where it sits in the viewer (the stage's bottom row with the toolbar, per views.md) and on a
   phone. A section in `views.md` (with its matrix rows), every number a configuration item.
2. **The plugin's model** for it, if missing: the current animation's time, duration, playing and loop, read-only, and
   `snapshot.seek` driven by the scrubber (a gesture: one step or none, as the design says). Small amendment with its
   design line; tests.
3. **`@molstar/ui`'s `PlaybackBar`** (`components/playback/`): headless model plus view, tokens only, light and dark,
   reduced motion; stories with variants for the author to iterate on (two or three layouts: compact, full, in the
   stage's bottom row), axe clean. Its `_spec`.
4. **Bound in the MolViewSpec stories**: the Struct\* stories' stage shows the bar for the story's snapshot animation.
   Seen in a visible pane, light and dark, scrubbing Animation's step.

**Checks**: the quick lane of the touched folders (the excludes), `pnpm -C packages/ui styles:check`, the type checks,
lint, format, `node packages/ui/_measure/sizes.mjs`, `no-design-citations`.
**Report** (under 400 words), with the story ids to look at and the questions for the author's iteration.
