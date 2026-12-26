# Struct\* viewer

**Beta**: Struct\* is new and still being tested; feedback is welcome, and Mol\*'s v5 viewer stays available. The app
sets `viewerSpec.badge` ("Beta"), which Home's heading and Help show.

The Struct\* app: `@molstar/struct-plugin` and its default UI, built by `scripts/esbuild/app.mjs`.

## Byte budgets

`budgets.json` holds one budget in bytes per output file; a production build fails when a file outgrows its entry (an
ESM entry counts what loads at start: the entry, every chunk it imports statically and what `molstar.preload` names).

- The budgets are loose tripwires, not targets: set about 5% above the build measured, so a small feature does not trip
  them and a jump that does gets a look; raised without ceremony when it is the right growth.
- A lane that adds bytes raises its entry by what it added, in its own commit (not in a shared one), so merges do not
  conflict on the manifest.
- A budget is a loose tripwire: a raise needs no approval, but a perf or allocation regression does.

## Hosting

`index.html` and `index.js` keep their names from build to build: let the browser ask for them anew at each visit
(`Cache-Control: no-cache`, or a few minutes at most). An old `index.js` names a start that a newer build no longer has,
and the page stays empty. The files in `chunks/` have their content's hash in their names and can be cached for good.

Copy a new build over the old one and delete the old chunks later, if at all: a page opened before still asks for them.
Where they are gone, the page says that it was updated and offers a Reload, which keeps the scene.

## The first load

`pnpm -C apps/struct-viewer measure:load --build` builds the app, serves it on this machine as GitHub Pages does and
prints how its start loads (`packages/struct/_measure/load.mjs` says how and takes other latencies, visits and builds).
