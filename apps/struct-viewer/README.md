# Struct\* viewer

**Beta**: Struct\* is new and still being tested; feedback is welcome, and Mol\*'s v5 viewer stays available. The app
sets `viewerSpec.badge` ("Beta"), which Home's heading and Help show.

The Struct\* app: `@molstar/struct-plugin` and its default UI, built by `scripts/esbuild/app.mjs`.

## Byte budgets

`budgets.json` holds one budget in bytes per output file; a production build fails when a file outgrows its entry (an
ESM entry counts what loads at start: the entry and every chunk it imports statically).

- A lane that adds bytes raises its entry by what it added, in its own commit (not in a shared one), so merges do not
  conflict on the manifest.
- A budget is a loose tripwire: a raise needs no approval, but a perf or allocation regression does.
