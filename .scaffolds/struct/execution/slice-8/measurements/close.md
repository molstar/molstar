# Slice-8's close (2026-12-02, `549ebd36f`, load ~5, no other test run)

- `merge-checks.mjs --full`: all green. The whole repo's quick lane 57 s (1,311 files, 11,990 tests; the 40 s budget
  is Struct*'s scoped lane: 19–36 s at the lanes' merges), medium 23 s; tsc, both storybook typechecks, lint, format,
  workspace, sizes, app build 0.
- Memory (MEMORY's guard): the run's tree 5,674 MB at most, a worker 1,333 MB, a file's end heap 638 MB (the guard's
  bound 640 MB: at its edge on the whole repo; it collects before failing).
- Sizes: the plugin minimal +150.9 kB (≤ +175; slice-6 +148.5), default +54.0 kB (≤ +350); the app's
  `struct-viewer.js` 9,043,784 B (budget 9,100,000).
- Perf tier (the plugin, `test:perf`): 6 files, 16 cases, each within its baseline (hover after a focus 939.99 against
  939.90 B a step; its leak control +87.8 B caught).
