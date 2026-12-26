# Plan: slice-12

The loop is [the method's](../../../_method/loop.md); the items are [checklist.md](checklist.md).

Work id `slice-12`. Struct\* in someone else's product, whole or in part. The author (2026-12-24): "i want the plugin to be easily
embedable into 3rd party solution, either fully or partially (e.g. pick and choose components, replace small UI parts
etc), i want to reduce the friction as much as possible".

What the audit found by writing ten integrations ([embed.md](../slice-10/audit/embed.md)): both ends work (the whole viewer in a call, the
headless plugin under one's own UI); the middle is missing. Replacing stops at a whole tab or one toolbar button, only the
sequence band mounts alone, and the first hour fails on small things. Part of [the polish](../../../workspace/plans/struct-polish.md).

## Done when

- Each of these is an example that is built and tested, with no import that is not a named entry: a canvas alone; a canvas with
  my React panel; the viewer less three tabs with one of mine; one menu row, one inspector block and the empty mark
  replaced; Scene alone in my layout; a page with a script tag; a Vite app reading a file from its own server.
- A newcomer needs two names before the first picture, whichever way they embed.
- A wrong id, field or part is refused by name, with the nearest right one.
- A test leaves out every part id in turn: nothing throws, no control shown leads to a view that is not there, no open waits forever.

## The designs

| Design | Lanes |
|---|---|
| [drafts/parts.md](drafts/parts.md) → `design/composition.md` | SPEC, PARTS, CANVAS, MOUNT |

## Stages and lanes

### Stage 1: the first hour (no design needed, but question 1)

- **FIXES-EMBED** (normal, a closed list): EMBED-1, 2, 6 to 10, 12 to 14, 17.
- **SPEC** (core): `overrides` and `add` typed, checks at creation; the views' context without the shell, its type only; the exports named and `./*`
  closed, here and in `@molstar/struct-plugin` (first a list of who imports what: `/places`, `/host-params`, the browser's ports, `/testing`).
- **CANVAS** (normal, after `slice-11`'s SHELL-FIRST): `createStructCanvas`, an entry of its own that does not pull the viewer.
- **DOCS** (normal): "Which way to embed", leave out, add, replace, your own panel, theming, your own source and format, React and Vite.
- Gate 1: the examples of a canvas, a React panel and the viewer less three tabs followed by someone from the docs alone.

### Stage 2: the middle

- **PARTS** (core, after slice-10's ACTIONS): built-in sections, inspector blocks, actions and the frame's single pieces as entries of the one list.
- **MOUNT** (core): `createStructUi`, one host with several mounts: Export first, it opens no other view; then Scene, an inspector, Selection.
- **REACT, SCRIPT** (normal): the `/react` entry; the script-tag build in the distribution.
- The novice pass (once, the docs and the published packages alone), one fix lane, the measurements, the last gate, Finalize.

## Research

None.

## Measurements

| What | Command | Budget | Stage |
|---|---|---|---|
| a canvas alone, gzipped at start | `node packages/struct/_measure/sizes.mjs` (a case added) | 1,040 kB, from 1,038 (1,245 by the root entry) | 2 |
| the viewer | the same | within its bounds | 1, 2 |

## Gate 0

1. **A location on the page's own origin is judged as the relative one it equals?** Any path for the person's and the host's reads, the page's
   folder for the `url` attribute, a scene file and a link. Recommended: yes (reworded by the review).
2. **How fine is a part?** Recommended: a section, an action, a single piece of the frame; not a field. Each id is API for 6.x; a section
   is left out and ordered, replaced only by a written contract.
3. **Close `./*` before 6.0, the plugin's too?** Recommended: yes; opening one later is additive, closing one is a break.
4. **A `/react` entry, or a recipe?** Recommended: the entry, React an optional peer.
5. **The script tag**: ES modules with chunks in the distribution, not the single 21 MB file. Recommended: yes.
6. **Named themes of one's own?** Recommended: documented tokens for 6.0; a registry later is additive.

## Risks, and out of scope

- **What breaks must land before the packages' first publish**: typed overrides, menu ids with an owner, `./*` closed, the narrower view context.
  All in SPEC; if a publish comes first, SPEC's come alone before it.
- MOUNT's size is estimated: Export is built first, then the rest is planned again.
- Out: open slots by a selector (rejected in `design/composition.md`), a theme registry.
