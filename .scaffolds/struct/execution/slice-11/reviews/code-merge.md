# `molstar.mergeStart`: the code read

Read: `scripts/esbuild/merged-start.mjs`, its use in `app.mjs`, `start-closure.mjs`, panels › The start. Built six times
into a scratch folder with the working tree's `app.mjs` (only the output folder changed): merged, not merged, both with a
marker at each module's end, both with one line of the start (`viewer/src/spec.ts`) changed. Run in Chrome (headless)
and in a macOS `WKWebView`. No file of the repository was changed but this one.

## Findings

1. **Medium: where a deploy replaces the folder, any change of the start takes every lazy module from an open page.**
   Each lazy chunk now names the start's hashed file, so it gets a new name whenever the start does. After the one-line
   change, the lazy modules an old page can no longer load: merged **216 of 216**; not merged 36 of 216. Seen in Chrome,
   the page opened before and used after: merged, `Load` answers "The loader could not be fetched: Failed to fetch
   dynamically imported module …"; not merged, the loader still came. The messages themselves are the same as before
   (the panels' "The Selection panel could not load" with Retry, "The command menu could not load"), but Retry can never
   work there and nothing says to reload the page; only the extension host knows the case (`StaleChunk`,
   `plugin/src/extensions/host.ts`). The project's own `scripts/deploy.js` is spared: it copies over the published
   folder and deletes nothing, so the old chunks stay (by reading). That is now something the app relies on, and it is
   written nowhere. Cure: say it in panels › The start and for those who host the build; make the host's stale-chunk
   case the shared one, for panels, the menu, the loader and lazy commands, and let it say to reload.
2. **Medium: the cost in the spec is understated.** It says a change of the start "changes the one file". The same edit
   gave 365 of 378 chunks a new name (11.0 MB), against 72 of 857 (1.0 MB) not merged. A returning visitor's cache is
   worth nearly nothing after a deploy, and the pages repository, which keeps every old chunk, grows by about 11 MB a
   deploy before compression. The trade may still be right; panels › The start should say it.
3. **Medium, latent: a page's start can run in a worker.** With a module worker and the page sharing a lazy module, the
   merged build runs the page's `index.ts` in the worker when that module loads (fixture: "PAGE START" ran in the
   worker; not merged, it does not). `lazyModules` leaves out only the worker's own entry, though its comment says a
   worker "never runs the page's start". No app has both today. Cure: refuse `mergeStart` with module workers, or leave
   out the lazy modules a worker's entry reaches.
4. **Medium, latent: a top-level `await import()` in the start never ends.** The lazy module waits for the start, which
   waits for it: no error, a blank page (fixture; not merged, it runs). None in the app now. Cure: the build fails when
   a module of the start holds a top-level await.
5. **Low: the merged plugin stands before the others.** For a lazy file that another `onLoad` also handles, only the
   merged one runs: a lazy `_generated/*.css.ts` is not squeezed (fixture). None of the app's 216 lazy modules is such a
   file. A lazy module with a `#!` first line fails to build, with a clear error.
6. **Low: source maps carry the injected line** (`sourcesContent` has `import "<absolute path>";` in front of a lazy
   module's first line), so a build with `--sourcemap` shows the build machine's path. Lines stay right. The built
   JavaScript has no such path.

## Checked and right

- **Once, and in order.** 3,621 marked modules ran in both builds, none twice, with all 216 lazy modules loaded, no
  error. The start is the same 2,034 inputs, nothing pulled in or left out; no input stands in two chunks. The merged
  start runs in the source's import order; the unmerged one breaks it in 353 places, so merging is the safer of the two.
- **Size.** Start with preloads: 486 files, 5,564,393 B, 1,933 kB gzipped → 7 files, 5,462,037 B, 1,761 kB gzipped.
  The metafile's bytes are the files' on disk, so `index.js`'s budget is still true.
- **Shape.** No static cycle between chunks; every lazy one imports the start's chunk, none imports `index.js`. A lazy
  import begun while the start is evaluated waits for it to end (fixture).
- **WebKit.** The merged and unmerged pages come up in `WKWebView`, all 216 lazy modules asked for at once: none hung or
  failed. Not tried: older Safari versions, iOS.
- **By reading.** Development builds, the single-file build and classic workers use the unmerged options; no other app
  sets `mergeStart`. The lazy modules' exports are the same in both builds.

## Second read: names that hold still, and the Reload

Read: `merged-start.mjs` (`steadyNames`, `checkMergedStart`), `load-module.ts` and what shows its answer. Built four times
into the scratch folder: as it is; one line of the start changed; a new export of the start that a lazy module uses;
one line of a lazy module changed. Run in Chrome and `WKWebView`.

**The first findings.** 1, 2, 3, 4 and 5 are cured. The line of the start now renames 1 chunk of 378 (5.5 MB; the spec's
"5 (5.8 MB)" is what the lazy line gave here). An open page whose folder is replaced loses none of its 216 lazy modules
to a change of the start, and 1 to the new export. The worker and the top-level `await` fail the build, by name; a lazy
style module is squeezed. 6 stands: with `--sourcemap` the maps still carry the build machine's path.

New:

7. **Medium: Reload throws the scene away without a word.** `codeFailed` (`ui/core/src/components/content/content-state.ts`)
   calls `location.reload()` at once. Seen: a page open, the folder replaced, Export, "The Export panel could not load:
   the page was updated since it was opened", Reload: the page starts anew and no question is asked. The light restore that
   could bring the scene back is off unless the page has `?restore` (by reading). It stands where a harmless Retry stood.
   Cure: let the host say what Reload does (`@molstar/ui` knows no scene): the viewer keeps the scene by its light
   restore and reopens it after, or says the scene goes and offers to save it; either needs its code in the start.
8. **Medium: in Safari a short loss of the network can be told as an update.** Safari names no module, so the page's own
   address is asked; if the network is back by then the answer is "updated" with Reload, and no Retry. With 7 that costs
   the scene. The same for code from another origin (the CDN build): the page's server answers for it. The comment says
   a wrong guess "helps as well"; it does not when there is a scene. Cure: with no address, offer both. (By reading: my
   `WKWebView` run had no failure to tell.)
9. **Low: a gone module is taken for a lost network** where the server answers `HEAD` with 405, a missing file with 403
   (some storage hosts), or a 404 without CORS headers from another origin: Retry, as before the change, never wrong
   but no help. A `GET` after a 405 would cure the first. `file:` keeps Retry, by reading.
10. **Low: the spec's "by one address (a query makes it a second module)" is stricter than needed.** With `index.js?v=1`
    the second `index.js` hands on the same start chunk: one start ran, all lazy modules came, also with a deploy after
    the page opened (the app's own first lazy parts bring `index.js` in at once).

Checked and right:

- **One name, one content.** Over the four builds no chunk of the same name differs in a byte. A name the start gives
  another meaning is no danger: the lazy chunk's own text holds the names it takes, so a renamed or gone one renames the
  chunk, and an unchanged text was right for either start. The new export renamed the 2 lazy chunks it touched.
- **Every name is there.** In each build every name a lazy chunk takes from `index.js` is among the start's 1,944 or
  1,945 exports, no lazy chunk names the start's file, no import dangles, and the metafile's sizes are the disk's.
- **A new page with an old cached `index.js`**: with the old chunks kept it runs the old start whole, and the new start
  its links ask for is fetched for nothing. With the folder replaced the page stays empty until the cache ends; a fixed
  `index.js` that names hashed chunks had this before the merge too. The reverse (old page, new `index.js`) runs the new
  one, by reading.
- **`HEAD`**, in Chrome against a small server: 404, 404 across origins with CORS and an HTML page in its place say
  "updated"; a dropped connection says Retry. A missing export is thrown as it is.
- **WebKit**: all 216 lazy modules at once through `index.js`: none failed or hung.
