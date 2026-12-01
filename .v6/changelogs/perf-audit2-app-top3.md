## Performance: perf audit 2, app-level (startup, start code, per-change walks)

- Startup: `ElementSymbol` memoizes the symbols it reads (at most 4096) instead of a table of 242k strings built when
  `@molstar/model` loads: every app, test worker and future worker starts with 22 MB less heap (35.3 → 13.3 MB after
  importing `PluginContext` + `DefaultPluginSpec` in Node), and that import is ~2× faster
- Build: an ESM app's entry budget (`molstar.budgets`) counts what loads at start (the entry and every chunk it imports
  statically), not the 7 KB entry stub, so a static import of a lazy part fails the build
- Plugin: `StructureInfo` visits the root models only when a root model is created or removed, not for every
  component; the measurement manager keeps its group from cell events instead of searching the whole tree on every
  state change. 500 structures: showing them all ~6 % faster; changing the theme, overpaint or removing one structure
  58 → 46, 57 → 37, 52 → 37 ms
