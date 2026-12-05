# Lane SINGLE: one file to open

**Model**: fast. **Owner**: a fresh agent (SHELL's is cold). **Base**: `struct-viewer`, in the worktree given at
launch (already reset and installed). Branch `struct/single`. Beside you: the lane named at launch.

**Why**: the author, 2026-11-26: "with the lazy loading: will we be able to create a static bundle too? so some people
could open just a single js file if they want to?" The build already has it: `cfg.single` in
`scripts/esbuild/app.mjs` (Prism's `app.md` §2) builds one more entry as one ES module with its lazy parts inlined.
Prism's app sets it (`apps/prism-viewer/package.json` › `molstar.single`, `src/single.ts`) and has a browser smoke page
(`smoke/browser/prism/`). Struct*'s app doesn't. [fixes.md](../fixes.md) Open, "A single-file viewer".

**Read first**: `scripts/esbuild/app.mjs` (the `single` path, its images, the budgets); Prism's `src/single.ts`, its
`molstar.single` and its smoke page and how `smoke/run.mjs` runs it; `apps/struct-viewer/src/` (the entry, how it
mounts, what it fetches at start: fonts, images, workers, wasm); Prism's `app.md` §2 for the single file's contract.

**Items**, a commit at each, a test each that fails on the parent:

1. **The single entry**: `apps/struct-viewer/src/single.ts` mounting the viewer as the app does, every lazy chunk
   inlined (esbuild's `splitting: false` through `cfg.single`), its images beside it as the build copies them; what
   the app fetches at start that a file can't (workers, wasm, fonts) handled as Prism's single file does, or named in
   your report with why. The manifest change (`molstar.single`, a budget for `struct-viewer.js` from its measured size
   plus 5%) is a hot file: give me the exact JSON and I apply it; build with it applied locally, never staged.
2. **A smoke page**: `smoke/browser/struct/index.html` opening `struct-viewer.js` (by a relative path, as from a file)
   and loading a bundled fixture, run by `smoke/run.mjs` as Prism's is; it fails when the page makes any script
   request but the one file (a lazy chunk left out) or shows an error. Proof: the check fails on a build without
   `single` (or with a chunk forced lazy) and passes with it; run it in Chrome headless.
3. **Docs**: the viewer app's README or the viewer `_spec`'s app section says how to build and use the single file
   (one line in each place it belongs); the changelog text in your report.

**How**: reuse the build's `single` path and Prism's pattern, never a second bundler config; nothing changes in the
app's normal build or its start budget; minimal code.

**Where**: a worktree on `struct/single`. Touches `apps/struct-viewer/src/single.ts`, `smoke/browser/struct/`,
`smoke/run.mjs` if it lists pages, the docs lines. Headers: `@author David Sehnal <david.sehnal@gmail.com>`, year
range to 2026. Hot files never staged: the lockfile, manifests (so `apps/struct-viewer/package.json`), configs, the
work folder, `.v6/`, `packages/struct/TODO.md`. Never `git stash`. No network. No browser pane. Leave nothing running.

**Checks**, each its own command from the worktree's root, green only on exit 0: `npx tsc -b`; `pnpm lint`;
`pnpm format:check`; `pnpm check:workspace`; `pnpm -C apps/struct-viewer build` (with your manifest change applied
locally); the smoke page; `pnpm test:unit apps/struct-viewer --exclude '**/*particle*/**' --exclude '**/*particle*'
--exclude 'packages/prism/**'`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system.

**Report** (under 300 words): commits; each item with its proof; the manifest JSON to apply; the single file's size;
what it can't do from a file and why; the changelog text; how to try it.
