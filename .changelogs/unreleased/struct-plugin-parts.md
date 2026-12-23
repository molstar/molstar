## Struct\*

- What the canvas can draw with (occlusion, shadow, outline, bloom, antialiasing, illumination, multi-sampling, …) is a
  part a composition names: `Canvas.with({ parts })` with the part itself, its code in the start, or its lazy loader,
  which shows in the settings and loads at the first use. `FullStructPluginSpec(canvas)` is every feature with the
  canvas given; the default spec has every part in the start
- The minimal plugin has no canvas part unless it is given: 1,375 → 1,265 kB gzipped
- The Struct\* app loads the effects that are off by default when they are first turned on (its start: 1,856 → 1,819 kB
  gzipped); a setting says while its code loads, and when it could not be loaded
- A viewer host given its own plugin spec does not carry the default one's code

## UI

- A params form's row takes a note under it (`note`): what a person should know of a setting, read out as it changes
