# GATE 1: stage A (what every area binds)

**Answered** (the author, 2026-11-25): "As recommended".

Stage A is merged: SIZES, GROUP, ENGINE, CORE, SCENE, SECSTORE, two code-mock lanes and the fix point (`e6f2b7811`).
**Answer with "as recommended, except G1-n: …"**; "Measured" needs no answer unless a number is wrong.

## Measured

| What | Number | Budget | Command |
|---|---|---|---|
| startup, the cold process | bare 88.5 ms, plugin 96.0 ms: **1.08×** | ≤ 1.5× and ≤ 400 ms | `pnpm test:heavy packages/struct/plugin` |
| heap after startup | bare 14.8 MB, plugin 15.3 MB: **+0.5 MB** | ≤ bare + 15 MB | the same |
| checkpoint at 10k cells | take 0.00 ms, 10 kept retain ~0 MB, **restore 22.8 ms** | ≤ 50 ms, ≤ 20 MB | the same |
| plugin bundle, minimal | 1,088 kB gz: **+56.7 kB** over the engine | ≤ +120 kB | `node packages/struct/_measure/sizes.mjs` |
| plugin bundle, default | the same as minimal (no default-only feature yet) | ≤ +350 kB | the same |
| `@molstar/ui`'s headless models | 65.8 kB gz (commands alone 59.4 kB) | < 203 kB min | `node packages/ui/_measure/sizes.mjs` |
| the seq viewer | 1,593.2 kB | < 1,600 kB (raised with its cause) | `node packages/seq/_measure/sizes.mjs` |
| quick lane | `packages/struct/plugin` 306 tests 2.2 s; `packages/ui/src/commands` 186 tests 0.75 s | seconds a package | `pnpm test:unit <folder>` |

Load 5.4 (other sessions): the timings are ratios against the bare engine in the same process, which load moves
together; read alone again at GATE 3.

**The minimal plugin's headless run**, by its tests: "the minimal and the default spec create in Node with the
default ports, and dispose"; "every scene command conforms on a loaded structure: params, when, results, effect, undo"
(1CBS); "a commit run is one undo step, restored by undo and put back by redo"; "a group is one step, all or nothing";
"dispose stops a group in flight: it ends failed and its checkpoint is restored".

## G1-1 The amendments stage A made to the frozen API

Each landed with its design line and the code mocks; none changes the composition:

- `@molstar/ui`: `group` with a bound `run` and `scope.group`; `groupHooks`; run options `origin`, `gesture`,
  `onProgress`, `callerSignal`; `CommandRun.progress`; `CommandResult.changed`; `CommandRefusal` with `field`; `begin`'s
  origin; every param kind checked.
- `@molstar/struct-plugin`: two contexts (built-ins: `engine`, `engineData`, `runs.guard`, `checkpoint`, `settle`,
  `composed`; extensions: the narrow one); async `init`/`dispose`; the `assets` hook and the read policy always
  outermost; `StructCommandContext.assets` bound to the run's own scope.
- The engine: `attachCanvas3d`/`detachCanvas3d`, `pendingWork` (with a `scheduled` kind), `behaviors.canvas3d.attached`;
  `@molstar/core`: `StateBuilder.To.untag` (you accepted it), `checkLocation`'s `relative`, exported policy helpers.

**Recommended**: accepted as small amendments (your freeze rule).

## G1-2 A known regression until slice-2

Redirects fail closed for `url`, `file` and `link` reads (a hop cannot be judged again until the network port follows
hops one by one); a browser reports it as a fetch failure. **Recommended**: accept; slice-2's network port lifts it,
and security.md says so.

## G1-3 `@molstar/ui`'s commands pull 72 kB of `@molstar/core` they don't use

`param-definition` brings linear algebra (38 kB), color (26 kB) and zip (8 kB) into every headless host that imports
ui's commands. **Recommended**: a lighter import path in core (the param kinds without the math), a public-API change
of core: a lane in slice-2 with its own measurement, not now.

## G1-4 Wave 3

**Recommended**: start SESS, LOOK and SEL as planned (stage B), with CANVAS carrying the camera's `cubic-in-out`.

## Where each answer goes

G1-1 into the plan's Re-plan line; G1-2 stays in security.md (no change); G1-3 into `packages/struct/TODO.md` and
slice-2's plan; G1-4 starts wave 3's briefs as written.
