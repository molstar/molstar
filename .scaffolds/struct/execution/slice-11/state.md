# State: slice-11   (updated 2026-12-24)

Branch: `struct-polish-261224`

## Where it stands

LOAD-BENCH, BOOT, SHELL-FIRST, SPLASH, LATE, MERGE and BAND built, not committed; BAND and Reload reviewed twice, passed; the start, and no graphics with its Retry, tried in the app. The lane's figures, cold, before → after, ms (medians of 5, isolated builds, interleaved):

| | shell | ready | waves |
| --- | --- | --- | --- |
| edge | 2903–2960 → 428–447 | 3272–3347 → 757–767 | 22 → 3 |
| fast4g | 5886–5981 → 2768–2774 | 6487–6593 → 3340–3344 | 22 → 3 |
| local | 200–341 → 180–189 | 319–527 → 303–304 | – |

First paint is later (edge ~154 → 180, local 16–28 → 112–120): the static links' cost, kept, as without them the edge shell took 930. Three waves, not
two: the WebGPU backend's shared chunks come third. Volume and particles are static, as creation awaited them; LATE may move them.

SHELL-FIRST and SPLASH: shell and ready as BOOT left them; the splash is gone at 440–450 on edge (was 1024–1031), 3051–3059 on fast4g (3644–3647),
192–195 local (605–626). A MolViewSpec's camera and canvas settings are kept by the camera and canvas features and applied at the attach.

MERGE (2026-12-25): the start is one chunk, 463 → 8 files with `molstar.preload`'s, 1,902 → 1,737 kB gzipped. Shell and ready, cold, before → after, ms:
fast4g 2784 → 2274 and 3382 → 2859, local 366 → 254 and 558 → 381, edge 513 → 562 and 867 → 907 (medians of 5, machine load about 8).

MERGE's review (`reviews/code-merge.md`), answered: the lazy chunks import the start through `index.js` and their hashes leave its out (a changed line: 365 → 5 new names, 11 → 5.8 MB; no import map needed); a chunk a deploy took away says so with a Reload; the build refuses a top-level await in the start and a worker that shares a lazy module with the page; the squeeze before the merge. Open: the injected line in source maps (6).

BAND (2026-12-25), 1CBS, medians of 5 in one run, before → after: the canvas's last move on fast4g 5727 → 3246 ms, local 636 → 505; moves of 96, 32
and 98 px → one of 98, before the structure is drawn. The load ends at 3548 → 3451 on fast4g, but 519 → 621 local: the band's code now runs while the
structure is built, not after. ENTRY's preload is dropped (plan.md).

Reload keeps the scene (viewer panels.md › The app › Reload). What saves it (238 kB, 80 kB gzipped) is fetched once the app is at rest, not in the start.

BAND's and Reload's review (`reviews/code-band-reload.md`), mended: the record is written as the page reloads, for its address and that reload (the navigation's type; one not used says so); what only the
person may read is asked about; the scene is kept until it is open, with a Retry; the canvas moves once for AlphaFold (134 px) and DNA (98), at 390 px too.

## In progress

Nothing.

## Next

1. GATE 1: the deployed page, cold and warm.
2. RETURN: LOAD-6 measured again.

## Blocked

Nothing.
