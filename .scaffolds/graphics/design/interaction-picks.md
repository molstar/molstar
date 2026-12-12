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
- **Events carry loci**: `current` (a loci), `buttons`, `button`, `modifiers`, `page`, `position`; not the
  `PickingId` they were made from.
- **Always on**: the helper picks whenever the pointer moves or clicks inside the canvas; no param turns it off.

## Rejected alternatives

- A synchronous read on every move: a stall each frame.

## Consequences

- A host with its own picking pays for the canvas's picks as well, and on WebGL a click's synchronous read stalls the
  frame.

## Tensions

- Picks built in for every host, against hosts that pick their own way.

## Self-check

The claim: every host wants the canvas's picks. Negated: some hosts pick themselves. That world explains two picks a
move; a switch or the id on the event answers it.

## In the specs

| Decision | Where |
|---|---|
| Hover; click; events carry loci; always on | interaction › Picks |
