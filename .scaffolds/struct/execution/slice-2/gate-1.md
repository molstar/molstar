# GATE 1: stage A (the surface, the commands, the shell)

**Answered** (the author, 2026-11-26): G1-5: "i think let's do this is a common library, because other apps might use
this in the future." The rest: "rest as recommended". So the lazy command stubs move to `@molstar/ui`'s command
manager (MENU, which owns ui's commands rows), the plugin using them from there.

Stage A is merged: FORMS, PUBLIC, CMDS, ENGINE2, SHELL, HOME and the fix point (`0e0f49fb9`, recorded `b14a00e35`).
**Answer with "as recommended, except G1-n: …"**; "Measured" needs no answer unless a number is wrong.

## Measured

| What | Number | Budget | Command |
|---|---|---|---|
| plugin bundle, minimal | **+130.1 kB** gz over the engine (+139.9 at the slice's start; PUBLIC's trim −11.3, CMDS +1.1, the rest +0.4) | ≤ +140 kB | `node packages/struct/_measure/sizes.mjs` |
| plugin bundle, default | −20.3 kB gz over the default engine | ≤ +350 kB | the same |
| the app's first load | 4.40 MB raw, 1.37 MB gz (the viewer's code 20.6 kB min; +117 kB gz over plugin-default) | 4.85 MB raw (set at SHELL's merge, 10 % room) | `pnpm -C apps/struct-viewer build` |
| `@molstar/ui`'s headless models | 194.3 kB min (commands 171.0) | < 203 kB (180) | `node packages/ui/_measure/sizes.mjs` |
| hover allocations | 30.54 / 160.51 / 1,228.00 / 939.86 B a step, at baseline | no growth | the plugin's `test:perf` |
| a drop's drag-over | 0 B (positive control +88 B) | 0 B | ui's `drop-target.quick.ts` |
| the params form | 64 params at three levels; an edit re-renders 1 field (3 with "N changed") | the changed field only | `params-representative.test.tsx` |
| quick lane | plugin 911 tests 5.0 s; viewer 84 tests 3.9 s; ui 1,189 tests 3.6 s | seconds a package | `pnpm test:unit <folder>` |
| medium lane, alone | 13 passed, 23 skipped (native GL: CI) | green | `pnpm test:medium <stage A's folders>` |

Load 7.5–8.5 (other sessions): the heavy lane and the timing bounds are **not read** here (G1-6).

## G1-1 Canvas clicks for a tool (CMDS)

The measure tool collects picks by `measurement.pick` only: the pointer bindings take every canvas click and nothing
lets a tool claim them. **Recommended**: a `tool.set` mechanism in the core feature (a tool claims the canvas's
clicks while active, Escape and a new tool release it), designed and built by SELECTION, which draws the measure
tool; `config.interaction.granularity.measure` used by it.

## G1-2 `scene.pick` means two things (CMDS)

Built: `scene.pick {point|ray}`, a canvas pick. Five mocks (Scene, Sequence, Volume, Particles, model-archive) use
`scene.pick {node}` for the tree's picked row. **Recommended**: keep the canvas meaning; SCENE designs the tree row's
command (its name in commands.md) and moves the mocks onto it as each view lands.

## G1-3 Volume streaming's in-flight abort (ENGINE2)

A removed stream drops its queue and aborts its read only on a direct `unregister` or `dispose`: off and undo wait
behind the read in the engine's state queue, and the engine's dispose leaves data-tree behaviors. **Recommended**:
leave it in the TODO (a third engine change) until a view needs it; VOLUME says if it does.

## G1-4 The public API's amendments in stage A

The root without the default spec (`/default`, `/loci`, `/session-io`; `breaking-v6-changes.md`); Snapshots out of the
minimal spec; a command's `queues` flag (a view command that may queue a commit); a checkpoint level's `session`
descriptor (one registry for undo and sessions; absent levels kept as passthrough); `InputObserver.clickSlop` and
`isClickMove` (`breaking-v6-changes.md`); `@molstar/ui`'s `dropTarget`, `Expandable`'s `fixedTitle`, a card's own
width, Escape claimed, `cornerRect`, the stage's bottom-row slots. **Recommended**: accept, each recorded in its spec.

## G1-5 Lazy command stubs live in the plugin (CMDS)

`commands/lazy.ts`'s `lazyCommands` loads a command's run from a chunk on first use (ui's lazy commands are lists made
synchronously, not loaded code). **Recommended**: keep it in the plugin; promote to `@molstar/ui` when a second
package needs it (promote on reuse).

## G1-6 The heavy lane and timings not read at this gate

**Recommended**: run the heavy lane and the perf tier alone at the next quiet moment (load under 3) during stage B,
with GATE 2 at the latest; a bound that fails then is a fix lane's.

## G1-7 `models.session.summary` (HOME)

Home's session line reads the scene's facts; session.md's `models.session.summary` is not built. **Recommended**:
SNAPSHOTS builds it (session.md is its design) and Home reads it then.

## G1-8 `check:workspace`'s two scripts on built `lib/` (FIX)

`registry-compare` and `composition-check` read built `lib/` in a fresh worktree. **Recommended**: a source mode for
both (as the export check now has), in stage B's FIX.

## G1-9 Stage B's order at the author's pace (2–3 agents)

Two view lanes at a time, the review as the short third. **Recommended**: SCENE and MENU first (the slicing plan's
B, 2), then SELECTION (with G1-1) and LOOKS, then HIST-LOG and SETTINGS, HELP and SNAPSHOTS, EXPORT and SEQ-BAND,
VOLUME and PARTICLES, STATE-TREE and PLACES; GATE 2 after PLACES; the novice and MEASURE after.

## Where each answer goes

G1-1 → SELECTION's brief; G1-2 → SCENE's brief and commands.md; G1-3 → `packages/struct/TODO.md` (there); G1-4 → the
specs (there); G1-5 → MENU's brief (ui's commands, its `_spec` §4.2); G1-6 → `state.md`'s Next; G1-7 → SNAPSHOTS' brief;
G1-8 → stage B's FIX brief; G1-9 → `state.md`'s Next and the briefs' waves.
