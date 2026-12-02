# Lane BEHAVIORS-CODE: the behavior registry and the built reactions as behaviors

**Model**: strong. **Base**: `struct-viewer` (`git reset --hard struct-viewer` first, then `git log --oneline -1` shows
the head commit your launch names, or a later one; stop otherwise). Branch `struct/behaviors-code`. Beside you: MOCK-B
(the code mocks under `packages/struct/storybook/`: theirs, not yours). Never stage or commit on the main checkout;
`package.json`, the lockfile, the inventory, `biome.json` and `.v6/changelogs/` are the orchestrator's (say what you
need in the report).

**Why**: the author (2026-11-25): "first class behaviors that have the register/update/unregister semantics, and not
"hardcoded features" .. the features could still be an abstraction over the behaviors in a way." The design is merged
(composition.md, Behaviors; the sheet B-1..B-8 in its Tensions). Wave 4 (HOVER's bindings, DATA's frame-on-load,
CANVAS's camera) builds on this.

**Read first**: composition.md, Behaviors (the contract, `plugin.behaviors`, the three layers, overrides, the default
behaviors' table, "A model keeping itself true is not a behavior"); events.md (delivery, groups); security.md (a run's
origin); commands.md (`group`, `behavior.*`); edge-cases.md EC-382..391; the code mock `code/api/behaviors.ts` (the
types to build to); `packages/struct/plugin/src/` and its `_spec/README.md`.

**Items**, a commit at each:

1. **The registry**: `StructBehavior`, `BehaviorTrigger`, `StructBehaviorContext`, `BehaviorHandle`, the typed
   `StructBehaviorTable`; the declared-trigger check; delivery in registration order before the host's listeners; the
   origin of a run is the trigger's (a state's: the run whose step changed it, `host` only outside any run); inside a
   group, delivery at commit, none on rollback; the depth bound (`config.behaviors.maxDepth`); a state trigger replays
   at register. The edge cases EC-382..391, each with a test.
2. **`plugin.behaviors` and the `behavior.*` commands** (effect `view`, never undone; `register` never `safe`); the
   three layers (composition, host for the run, person kept in `settings` under `behaviors.<id>`, never in a session:
   B-1); params merge by key and tables by entry (`null` removes); off is not gone; `reset`; `models.behaviors`
   reactive; `models.settings.uiTheme` (B-6).
3. **Features over behaviors**: `StructFeature.behaviors`, the composed list (features in spec order, extensions,
   then a host's), `overrides` typed by the closed set of ids (B-2: an unknown key fails creation, EC-221), `null`
   removes, a same-id behavior replaces in place, `{ enabled, params }` patches; an extension's behaviors through its
   narrow context, unregistered with it.
4. **The built reactions**, each classified by the design's rule and moved: a reaction that runs a command a person
   could run becomes a behavior with its id, trigger, params (its old config item) and default; one that keeps a model
   true stays the model's (say why in a line). At least: SCENE's and SECSTORE's reactions; SEL's
   `selectionFollowsStructures`, `selectionMarks`, `currentFollowsSelection`, `focusFollowsStructures`,
   `focusStillThere` (the focus clearing on gone atoms is the model's; `focus.behavior.on-switch` re-resolves); LOOK's
   layer re-resolution (`runs.finish`: likely a runner rule, keep it unless the rule says otherwise); SESS's
   `followEngineList`, `playbackTick`, `transitionTick`; properties' auto-attach (`scene.behavior.properties-on-load`);
   `core.behavior.keep-light`. Grep for what else subscribes and runs a command. Behaviors whose feature is not built
   yet (pointer bindings, keys, frame-on-load, tiles, audio, annotation) stay for their lanes; register the ids the
   built features own only.
5. **Docs**: the plugin's `_spec/README.md` (a Behaviors section, the codes, the Configuration rows); composition.md
   only if the code shows the design wrong (say so in the report; do not change the frozen shape).

**Rules**: a behavior never writes a model or the engine itself; a feature's `init` only wires. The minimal plugin stays
≤ +120 kB over the engine (`node packages/struct/_measure/sizes.mjs`; wave 3 left +106.9 kB): measure at item 1 and at
the end, trim first. Startup stays within GATE 1's numbers (`pnpm test:heavy packages/struct/plugin`, at the end).
Shuffled repeats (B2): the quick lane over `packages/struct` three times, one with `--sequence.shuffle`.

**Checks**: `npx tsc -b`; `pnpm lint`; `pnpm format:check`; `node scripts/workspace/assets.mjs` then `pnpm
check:workspace`; `pnpm test:unit packages/struct packages/ui`; `npx tsc -p packages/struct/storybook/tsconfig.json`;
negative probes (`@ts-expect-error`) for an unknown override id and a wrong param type in the plugin's own tests.

**Report** (under 500 words): commits; the classification table (reaction, became, id or why not); sizes and startup
with their commands; what the orchestrator must add (package.json `_test` entries, changelog line); questions with a
recommendation each.
