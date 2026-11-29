# Assembly symmetry: open items

- **Select mode squeezes Scene's panel** (the layout check, 1280 px: Scene's toolbar 13 px past its panel, the panel at
  `MinGroupSize`, 180 px) when this extension is composed and the sequence band shows four chains. Intermittent: seen
  twice in nine runs (each the first run after a Storybook build, concurrency 8; PAE's stories too, the rail's "⌘K");
  never serially, nor in CPU-throttled probes of the shell's node widths and of `--msui-shell-size`. Cause not found:
  the shell's `#clampSizes` (a shell width under 620 px at some moment) and `resize` are what write 180.
