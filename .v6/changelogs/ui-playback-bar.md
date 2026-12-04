## UI: the playback bar

- `@molstar/ui`'s `PlaybackBar` (`components/playback/`): one bar for a story's steps and the current step's
  animation, or a trajectory's frames, over `PlaybackSequenceModel` and `ClipModel`; `foldable` folds the animation's
  scrubber behind one control (`expanded`, `onExpand`, kept by the host), `variant="inline"` for a card's step row; a
  step without an animation shows nothing of one (`reserve` keeps it, disabled); the animation's button a replay glyph,
  never the story's play. `Button` takes `aria-expanded` and `aria-controls`.
- Struct\* plugin: the story's keys on the canvas, its commands' own and changed through `core.behavior.keys`: ← → a
  step, Space `snapshot.toggle-play`, `,` `.` `snapshot.frame-back` and `snapshot.frame-forward` (the animation a frame).
