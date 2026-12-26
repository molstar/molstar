# Plan: slice-11

The loop is [the method's](../../../_method/loop.md); the items are [checklist.md](checklist.md).

Work id `slice-11`. The first load. The author (2026-12-24) asks to optimise it, above all on the deployed site, and to "make this feel
snappy"; and "every action the user takes should have "instant feedback", even if takes longer", of which opening the page is the first.

What the audit found ([load.md](audit/load.md)): it is not size first. Making the plugin awaits about 20 network round trips one after another:
the message catalog, the extension host, then each feature's `init`, several of which `import()` a chunk. Deployed, with the CDN's edge
cold, the splash stays 4.3 s (one run), of which 2.6 s is that queue; with the edge warm 1.4 s. On Fast 4G 6.8 s, 3.3 s of it the queue and
about 60 ms of that work. A throwaway patch that asks for them together gave 3.7 s; with the rest of the plan 2.6 s. An
embedder's page has the same queue, so the fix is the plugin's, not the page's alone. Part of
[the polish](../../../workspace/plans/struct-polish.md).

## Done when

- Creation awaits no code that is not already in the page's start: a check over the sources; at most two waves in LOAD-BENCH.
- At 130 ms a request the shell is up within 1 s (2.9 s today; the patch 0.4 to 0.5 s).
- On Fast 4G the splash is gone within 3.2 s (6.8 s today; the patches 2.6 to 3.1 s) and `?pdb=1cbs` is drawn within 3.5 s (7.3 s today).
- The size budget counts what is fetched before the viewer is ready.
- Nothing the person looks at is moved by a part that arrives later.
- Loads, sessions and format detection are the same whichever part arrives last.

## The designs

| Design | Lanes |
|---|---|
| [drafts/boot.md](drafts/boot.md) → `design/composition.md` (Creation) | BOOT, SHELL-FIRST, LATE |

## Stages and lanes

### Stage 1: the queue

- **LOAD-BENCH** (small): the audit's way of measuring made a tool in the repository: a production build served as Pages serves it, the
  waterfall, the marks. First, so every figure below is taken the same way.
- **BOOT** (small): what creation awaits imported statically; the budget and `plugin-size.md` say the true start; the preload links.
- **MVS-HEADLESS** (small): MolViewSpec with a camera or canvas node loads with no canvas. A bug in Node today.
- **SHELL-FIRST** (core, after MVS-HEADLESS): the canvas's making a state; what waits for it; the viewer resolves with its shell.
- **SPLASH** (small, after SHELL-FIRST): gone at the shell; no floor and no fade when the star has not shown yet.
- Gate 1: the deployed page, cold and warm, looked at by the author.

### Stage 2: less to wait for

- **LATE** (normal, after ui's ACTIVITY): particles, then the volume engine; their formats declared, CellPack's test in the start.
- **ENTRY** (dropped, 2026-12-25): the entry of `?pdb=` asked for from the page. It gained 100 to 150 ms on Fast 4G and nothing locally, and
  it cost an address template copied into the page and a read made before the read policy judges it. LOAD-10 went to BAND.
- **BAND** (normal): the sequence band's room kept from the start of a load, so the structure does not jump; LOAD-10, the analytics after ready.
- **MERGE** (normal): the start's files into one. How is its first question: the bundler has no setting for it, and cutting by size broke the order.
- **RETURN** (only if LOAD-BENCH still asks for it after MERGE): a service worker, cache first for hashed chunks, never the page.
- Small, now: the v5 viewer's worker deletes every cache of the origin but its own (`data/pwa/sw.js`): only its own old ones.
- The measurements, the last gate, Finalize.

### Later, a plan of its own

The shell drawn in the page before any code, generated from the real one: a prototype showed the panel within 0.5 s.

## Research

None.

## Measurements

LOAD-BENCH names the command; budgets are loose, a regression is looked at.

| What | Command | Budget | Stage |
|---|---|---|---|
| waves before ready | LOAD-BENCH's | 2, from about 20 | 1 |
| shell up, 130 ms a request | LOAD-BENCH's, heavy lane | 1 s, from 2.9 | 1 |
| splash gone, Fast 4G | the same | 4 s, from 6.8 / 3.2 s | 1 / 2 |
| `?pdb=1cbs` drawn, Fast 4G | the same, by hand (the network) | 3.5 s, from 7.3 | 2 |
| fetched before ready, gzipped | the app's size check, on the boot set | 2,325 kB today, then no more / less particles' 240 | 1 / 2 |

## Gate 0

1. **`createStructViewer` resolves before its canvas exists?** A page without graphics then gets a viewer that says so, where
   creation rejects today. Recommended: yes, with a state to await, before the first publish.
2. **The splash: gone as soon as the shell is there, the star seen only when the load is long?** Recommended: yes; the shell drawn in the page later.
3. **A service worker for the beta** (the v5 viewer has one)? Recommended: not yet: most of what it saves is the queue BOOT removes (changed by the review).
4. **The start's files merged?** Recommended: yes, after BOOT is measured; a deploy then costs a returning person more of the cache.
5. **Particles not in the first wave**, so a particle file waits for its code, and no other file does? Recommended: yes, the wait shown.

## Risks, and out of scope

- LATE changes "each `init` awaited, in the composed order": the audit only timed it, it did not test it.
- SHELL-FIRST's cases: a MolViewSpec with a camera in the address, a dispose while the canvas is made, no graphics, a load done first.
- MERGE: cutting the merged file by size broke the order of evaluation (import cycles).
- Not measured: a phone, Safari, Firefox, the author's own connection.
- Out: graphics out of the start ([plugin-size.md](../../../workspace/plans/plugin-size.md), step 5), the only thing that cuts the 2 s of
  download on Fast 4G; the camera helper's labels, most of the canvas's 110 ms (`@molstar/graphics`').
