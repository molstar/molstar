# Lane BEHAVIORS: first-class behaviors in the designs and the code mocks

**Model**: strong (a composition change). **Base**: `struct-viewer` (`git reset --hard struct-viewer` first, then `git
log --oneline -1` shows the head commit your launch names, or a later one; stop otherwise). Branch `struct/behaviors`.
Beside you: wave 3's lanes merging (code, not designs). Never stage or commit on the main checkout.

**Why**: the behaviors drift note (resolved: composition.md, Behaviors), decided by the author (2026-11-25): "first class behaviors that
have the register/update/unregister semantics, and not "hardcoded features" .. the features could still be an
abstraction over the behaviors in a way." Wave 4 (HOVER's bindings, CMD's keys, CANVAS's camera) builds on it.

**Read first**: the drift note; composition.md (the spec, features, `Feature.with`, overrides, places, two contexts);
events.md (events and states, Changing behavior: bindings); plugin-context.md (Behaviors, Settings, the engine's
behaviors); interaction.md (Click); commands.md (every effect a command; `group`); every design with a reaction among
its config items (grep `config\.[a-z.]*(auto|follow|on[A-Z]|switch\.focus)`); the code mocks
`packages/struct/storybook/src/_stories/design/code/{api,examples}`; the built plugin `packages/struct/plugin/src/`
(`spec.ts`, `plugin.ts`) to see what exists.

**Items**, a commit at each:

1. **The behavior contract** (composition.md, a new section; the code mock `api/behaviors.ts`): a behavior is
   `{ id, label, description?, params (PD), triggers, register(ctx, params) → { update(params), unregister() } }`;
   its effects are commands run through the context (recorded, undoable or not by their effect, the same in Node); its
   triggers read `plugin.events` and `plugin.models` only. `plugin.behaviors`: `list()`, `register(behavior,
   params?)`, `update(id, params)`, `unregister(id)`, `enabled(id)`/`setEnabled(id, on)`; each a command too
   (`behavior.*`, effect `view`, never undone; their on/off and params are preferences). Ids `<owner>.<kind>.<name>`.
2. **Features over behaviors**: a feature bundles models, commands and the behaviors it registers by default
   (`StructFeature.behaviors`); the spec composes them; `overrides` replaces or removes a behavior by id (`null`), as
   places do; an extension registers behaviors through its narrow context. A feature's own code never reacts on its own:
   every reaction is a behavior.
3. **The built-in reactions become default behaviors**, each designed (id, trigger, effect, params, default on/off),
   their config items turned into the behaviors' params (with a Configuration row each): at least the camera's frame on
   first load, properties' auto-attach, focus on a structure switch, particle tiles following the camera, the background
   following the UI theme, the audio step; and any other the grep finds.
4. **Bindings and keys are behaviors**: `config.bindings` (pointer gestures → commands) and the keymap become behaviors
   with gesture or key triggers (one behavior per table, its params the table), so a host's change is an `update`;
   events.md and interaction.md, Click, follow.
5. **The edge cases**: a behavior that throws (unregistered, an issue, never the plugin down); two behaviors on one
   trigger (order by registration, both run); a behavior's effect refused (its outcome logged, no retry); a behavior
   registered while its trigger's state has a value (it runs once now or not: say which, per kind); unregister during
   its effect. New EC ids after the last one.
6. **The code mocks**: `api/behaviors.ts`, `StructFeature.behaviors`, `plugin.behaviors`, the examples (a host adding a
   behavior, replacing one by id, switching one off at runtime); probes (`@ts-expect-error`) for a behavior's params
   and an unknown id in `overrides`.
7. **What the built code must change** (the report, not code): `packages/struct/plugin/src/` places that react today
   (SCENE's, SECSTORE's, wave 3's), each with the behavior it becomes: the input to a lane after this one.

**How**: terse, a rule and its reason; a rewrite keeps its identifiers (EC-, F- ids, spec sections); configurable when
in doubt; never cite designs by number in code.

**Checks**: `npx tsc -p packages/struct/storybook/tsconfig.json`; `npx biome check` on the mocks; then `git add` your
paths and run `node .scaffolds/_method/_checks/links.ts` and, with `--instance .scaffolds/struct`,
`designs-in-specs.ts`, `no-design-citations.ts`, `defaults-designed.ts`, `file-size.ts`, `closed-work.ts`.

**Report** (under 500 words): commits; the contract in a few lines; the default behaviors in a table (id, trigger,
effect, default); item 7's list; the questions an answer did not settle, each with a recommendation.
