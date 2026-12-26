<!-- The audit of 2026-12-24, kept as reported; its tools and throwaway patch are not kept. -->

# LOAD: the first load of apps/struct-viewer

## 0. How it was measured

- Local Chrome, headless, over the DevTools protocol (repo's Playwright), Metal, 1440x900, Apple M4 (10 cores). WebGPU was used unless
  said. Production build of `cf97bca87` on a local HTTP/2 server: gzip 6, `max-age=600`, weak etag, as GitHub Pages sends. The deployed site
  (`https://molstar.org/struct-viewer/beta/`, built 2026-12-07, so older than this code) by plain GETs with the two analytics hosts blocked.
- Medians of 2 to 6 kept runs (the first of each set dropped), except the cold-edge figure: ONE run. "Load" is the 1-minute load average.
  Other lanes were running: early sets had load 8 to 16, the comparison tables 2 to 5. Compare within a table, not across.
- Fast 4G = Chrome's preset (165 ms a request, about 8.1 Mbit/s); 4x = CPU slowdown. The emulation adds its latency per request.
- Marks were added in a throwaway patch. "ready" is `struct-viewer:ready`; "gone" is the splash removed. In the patched variants `ready` is
  sent when the shell is mounted, BEFORE the canvas: there it means "the shell is usable", not "the canvas is up".

## 1. The answer

**The splash is long because the start makes about 20 network round trips one after another, after the code has arrived.** Features `import()`
a chunk inside `init`, and `createStructPlugin` awaits each `init` in turn. Bytes come second, CPU third.

Deployed site, wired connection, one run after 10+ idle minutes (the CDN edge no longer held the files), ms:

| | |
|---|---|
| HTML in | 236 |
| `index.js` in | 407 |
| the 309 static chunks in | 1,314 |
| ~20 serial waves of 1 to 23 small files, ~130 ms each | 1,348 to 3,917 |
| shell in the page | 3,917 |
| canvas, `ready` | 4,030 |
| splash gone | **4,305** |

With the edge warm the same page takes 1,414 ms: each wave then costs ~20 ms. GitHub Pages' files live 600 s, so a rarely visited beta will
often be cold. I think this is what the author sees ("especially on the deployed version"): inferred, not confirmed with them.

### Current code, local production build (`marks`: the unchanged app plus marks)

| ms | evaluated | plugin made | shell mounted | ready | gone |
|---|---|---|---|---|---|
| cold, unthrottled | 104 | 160 | 184 | 322 | 637 |
| cold, 4x CPU | 267 | 445 | 549 | 1,048 | 1,450 |
| cold, 130 ms a request (a cold edge) | 489 | 2,866 | 2,898 | 3,291 | 3,574 |
| cold, Fast 4G | 2,512 | 5,856 | 5,886 | 6,553 | 6,830 |
| cold, Fast 4G and 4x | 2,571 | 5,979 | 6,078 | 6,997 | 7,290 |
| warm, unthrottled | 47 | 93 | 102 | 182 | 534 |
| back after 10 min (all revalidated), Fast 4G | 1,130 | 4,129 | 4,142 | 4,574 | 4,847 |

On Fast 4G making the plugin takes 3.3 s, of which about 60 ms is work (the unthrottled row).
Deployed: 1,414 gone unthrottled (warm edge), 6,562 Fast 4G, 7,082 Fast 4G and 4x, 561 warm cache.

### What patches gave (splash gone, ms; shell mounted in brackets)

| Variant (cumulative unless said) | 130 ms a request | Fast 4G | unthrottled | 4x CPU |
|---|---|---|---|---|
| now | 3,574 (2,898) | 6,830 (5,886) | 637 (184) | 1,450 (549) |
| `par`: the init chunks requested together at creation | 1,244 (823) | 3,709 (3,246) | | 1,469 (560) |
| + particles' engine not awaited | | 3,553 (3,074) | | 1,448 (545) |
| + splash hands over at the shell, canvas after | | 3,392 (3,085) | 616 (167) | 1,089 (530) |
| + `modulepreload` of the boot, entry preload (`best`) | 796 (407) | 3,105 (2,719) | 617 (162) | 1,099 (524) |
| + the start merged into few files (`merged-boot`) | 851 (466) | **2,559 (2,184)** | 646 (190) | 1,117 (572) |

- `modulepreload` of the static start ALONE, no other change: 7,096 to 6,781 on Fast 4G (load 13). It is not the fix.
- `modulepreload` of everything fetched before ready, no code change: 7,096 to 3,619 (same set). **An HTML-only change halves it**, for the app only.
- WebGL2 (WebGPU off): the same shape: 6,767 to 2,517 on Fast 4G, 678 to 673 unthrottled.
- Unthrottled nothing moves "gone": the splash's own floor and fade are what is left (LOAD-4).

### `?pdb=1cbs`, first picture (entry from PDBe over the real network, so these vary)

| ms | now | `best` | `merged-boot` |
|---|---|---|---|
| unthrottled | 763 | 703 | |
| 4x CPU | 2,090 | 1,710 | |
| Fast 4G | 7,340 | 3,380 | **2,847** |

## 2. Findings

**LOAD-1. About 20 serial round trips before the shell.** Failure. Normal. `struct/plugin`. Seen (waterfall), read (code).
`plugin.ts:148` awaits the message catalog, `:644` the extension host, `:649` each `init` in turn. Awaited imports inside them:
`features/structure/index.ts:618`, `selection/languages.ts:55`, `features/data-loads/index.ts:368`, `features/trajectory/index.ts:502`,
`features/volume/index.ts:594` then `:599`, `features/particles/index.ts:389`; then the focus surroundings, the canvas's `view-props` and the
backend. Embedders get the same waves from their own bundler, so an HTML fix alone does not help them.

**LOAD-2. The size budget does not see what loads before ready.** Confusing. Small. `scripts/esbuild`. Seen.
`start-closure.mjs` counts static imports: 395 files, 1,625 kB gzipped. Before ready the page fetches 469 files, 2,325 kB on the wire (headers
included). The particles feature is most of the rest: 98 + 141 kB gzipped in two waves, on every start. Moving code from the start to an awaited
`init` lowers the budget figure and makes the load slower.

**LOAD-3. The splash waits for the canvas.** Confusing. Normal. `struct/viewer`, app. Seen.
The shell is mounted at `viewer.tsx:610`; `:632` then awaits `attachCanvas`, and `index.ts:26` sends ready after all of `composeApp`. Cost:
~140 ms unthrottled, ~500 ms at 4x, ~670 ms on Fast 4G (the WebGPU backend, 157 kB gzipped, is only requested then). Nothing found forces the
order: the plugin takes a canvas before or after a load (`engine/views.ts`, the `EngineViews` comment), and the patched shell worked with the
canvas arriving later.

**LOAD-4. The splash's own timing is the limit on a fast or warm load.** Polish. Small. App. Seen.
`index.html:136` holds it 250 ms, then two frames, then a 240 ms fade (`:53`). Warm, the app is ready at 182 ms and the splash is gone at 534.
The spec says "no sooner than a second" (`viewer/_spec/panels.md`, The splash); the code and its test say 250 ms: the spec is out of date.

**LOAD-5. 395 small files in the start.** Polish. Normal. `scripts/esbuild`. Seen.
183 are under 1 kB gzipped. Discovery is one level deep (the entry names all 394), so depth is not the problem; the count is. Merged into one
chunk the closure is 1,432 kB instead of 1,625 (-12%) and evaluates ~0.5 s sooner on Fast 4G; unthrottled it is ~35 ms later. Splitting the
merged chunk by size broke the evaluation order (`q.zero is not a function`): import cycles, so a merge needs care.

**LOAD-6. A return visit after 10 minutes repeats the waves.** Confusing. Normal. App, `scripts/deploy.js`. Seen (emulated with `max-age=0`).
Every file is revalidated: 4,847 ms on Fast 4G against 538 with a fresh cache. Pages cannot set headers, though chunk names are hashed. The v5
viewer deploys a service worker (`deploy.js`, `addPwa`; `data/pwa/sw.js`); Struct* has none.

**LOAD-7. The entry is fetched only after everything else.** Polish. Small. App. Seen.
With `?pdb=` the request leaves at 6.8 s on Fast 4G. Preloaded from the HTML it was used by the plugin with no second download.

**LOAD-8. The sequence band arrives after the picture and moves it.** Polish. Normal. `struct/viewer`. Seen (`sheet.png`).
On Fast 4G Seq*'s chunks (47 files, 513 kB gzipped) are requested once the structure is in; the band appears 1 s or more after the picture and
the canvas shrinks under it, so the structure jumps.

**LOAD-9. Making the canvas blocks the main thread.** Polish. Normal. `graphics`. Seen.
~110 ms, ~400 ms at 4x. In a profile of a warm, unminified build, 32 of the ~54 ms in `create` are the camera helper, 22 of those its text
labels (a font atlas).

**LOAD-10. The analytics iframe runs during the start.** Polish. Small. `scripts/deploy.js:50`. Read.
`web3dsurvey.com`'s collector loads beside the app. I measured no clear cost (1,349 with, 1,414 without, within noise). Loading it after ready is
free.

### What a person sees (Fast 4G, `?pdb=1cbs`)

| | now | `merged-boot` | with the shell drawn in the HTML |
|---|---|---|---|
| 0.1 s | white | white | white |
| 0.5 s | the star fading in | background | the panel and rail, inert |
| 1 s, 2 s | the star | the star | the same |
| 2.5 s | the star | the app fading in | the app |
| 3 s | the star | the structure | the structure |
| 4 s | the star | the structure, moved by the band's room | the same |
| 7 s | the app, empty canvas | done | done |
| 7.5 s | the structure | | |

The third column is a crude prototype (`sheet2.png`): the shell's own DOM (310 nodes, 5 kB gzipped) and its CSS (26 kB) in the HTML; first paint
stayed at ~200 ms. Its icons were the wrong size (the splash's `svg` rule).

## 3. The pattern: a boot plan

1. **A part declares what its `init` needs; creation requests it all at once.**
   ```ts
   interface StructFeature {
     /** The chunks `init` awaits: requested together as creation starts. */
     readonly boot?: readonly (() => Promise<unknown>)[];
   }
   ```
   `createStructPlugin` starts every part's `boot`, the catalog, the extension host and (given a canvas) the backend before its first await.
   `init` still awaits in the composed order, so registration order and all-or-nothing hold. Helps every embedder.
2. **Not needed for the first screen: registered late, not awaited.** Particles first, then the volume engine. The feature's commands, format
   detection and session opens await it, and `settle` counts it. My patch only dropped the await for particles: it shows the time, not that those
   paths are right.
3. **The build knows the boot set**: the static start plus the declared boot chunks. It writes the `modulepreload` links, and the budget counts it.
4. **The viewer is up before its canvas**: `createStructViewer` resolves with the shell; `viewer.view` arrives later with a state to await. URL
   loads can start before it.
5. **The page**: the splash goes at the shell, with no floor and no fade when the star has not shown yet; `?pdb=` preloads its entry from the
   provider's own URL template (`load/config.ts:146`), not a copy; a service worker, cache first for `chunks/`; later, the shell drawn in the HTML.

**Order**: 1, 3 and 4 with the splash; then 2 and the entry preload (all of these together are `best`: 6.8 to 3.1 s on Fast 4G); then merging files; then the
service worker; then the shell in the HTML. Taking graphics out of the start (plan step 5) is the only thing that cuts the ~2 s of download on
Fast 4G; `@molstar/graphics` is 1.49 of the start's 4.72 MB minified.

**Tests**
- Medium, no clock: with every `import()` held, creation has requested all its boot chunks before the first resolves (at most 2 waves).
- Build: the budget on the boot set, bytes and file count.
- Heavy, Chrome: nothing fetched before the shell is missing from the preload list; at 130 ms a request the shell is up within 1 s (`itWithin`;
  `best` gave 407 ms).

## 4. Rules and designs this changes

- `plugin/_spec/architecture.md`, Lifecycle: "each feature's `init` (awaited: it may be async), all in the composed order". Kept, with requests
  made ahead; item 2 is an exception to it.
- `.scaffolds/struct/design/composition.md`, Creation: the viewer mounts "the stage and the canvas" before `ready`.
- `viewer/_spec/panels.md`, The splash: "no sooner than a second", "seen rather than flashed".
- `.scaffolds/workspace/plans/plugin-size.md`: a part that "loads at once after the start ... helps the first response, not the total". Untrue where
  creation awaits it. Its tables count the static start only.

## 5. Questions for the author

1. May `createStructViewer` resolve before the canvas exists (hosts reading `viewer.view` at once would find none)? Recommend yes, with a state to
   await, before the first publish.
2. Keep the star, or draw the shell in the HTML? Recommend the splash change now, the drawn shell after the rest: it must be generated from the real
   shell, or it drifts.
3. A service worker for the beta? Recommend yes, chunks only, never the HTML, so a deploy shows at once.
4. Merge the start's files? Recommend yes, after the boot plan; a deploy then invalidates more of the cache.

## 6. Not verified

- The author's own connection and cache state; a real phone, Safari, Firefox.
- The cold edge beyond one run (the 130 ms emulation agrees with it).
- The merged build beyond loading, 1cbs and no page errors. No test suite was run on any patch.
- Whether loads, sessions and format detection are right with particles registered late.
- Shader compile time on its own.
