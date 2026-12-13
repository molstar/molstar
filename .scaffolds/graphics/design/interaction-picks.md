# Interaction picks: the canvas identifies what is under the pointer on move and click

## Intent

`Canvas3dInteractionHelper` (`canvas3d/helper/interaction-events.ts`) turns pointer input into hover, click and drag
events with the loci under the pointer, so a host reacts to what is pointed at without picking itself.

## Precedents

- Engines' pick buffers read back asynchronously (a frame late) to avoid a stall: taken for hover; a click reads
  synchronously where the context can, else waits for the asynchronous read.

## Decision

- **Hover**: on a move (throttled to `maxFps`), an asynchronous identify (`canvasAsyncIdentify`); its result emitted as
  a hover event with the loci and position when ready.
- **Click**: a synchronous identify where `synchronousIdentify` holds (WebGL), else the asynchronous one awaited; then
  a click event with the loci and position.
- **Events carry loci and their id**: `current` (a loci), `buttons`, `button`, `modifiers`, `page`, `position`, and
  `pickingId`, the id the loci was made from (none where nothing was picked); a hover sent again on a modifier keeps it.
  Why: a host that keys its own data by the id reads it, not the loci.
- **Picks switchable**: `picking: 'on' | 'off'` (on by default). Off: no identify on a move or a click; the hover and
  click events still fire, with an empty loci and no position. Why: a host that picks its own way pays for one pick.

## Rejected alternatives

- A synchronous read on every move: a stall each frame.
- Picks off by not subscribing to the events: the helper picks whether or not anyone listens.

## Consequences

- A host with its own picking turns the canvas's off; one that keeps them reads the id or the loci, as it needs.

## Tensions

- Events that fire with no pick: a subscriber sees an empty loci, not silence, so pointer tracking keeps working.

## Self-check

The claim: every host wants the canvas's picks. Negated: some hosts pick themselves. Both hold: the switch serves the
second, the default the first.

## In the specs

| Decision | Where |
|---|---|
| Hover; click; events carry loci and their id; picks switchable | interaction › 1. Picks |
