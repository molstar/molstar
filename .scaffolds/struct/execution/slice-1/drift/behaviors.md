# Drift: reactions hard-wired in features, no first-class behaviors

**Level**: design-vs-architecture. **Proposed outcome**: design-wrong (decided by the author, 2026-11-25).

**What**: composition.md makes the feature (`StructFeature`) the only composable unit, fixed at creation; what the
plugin does on its own when something happens is a config item inside a feature (`config.camera.autoFrame`,
`config.properties.autoAttach`, `config.scene.switch.focus`, `config.particles.tiles.follow`,
`config.canvas.background.followUi`, `config.audio.onStep`) or a pointer binding (`config.bindings`, events.md). A host
can tune each, but cannot add its own reaction the same way, list them, switch one off at runtime or replace one.

**Where**: composition.md (the spec, features, `Feature.with`), events.md (Changing behavior: bindings), plugin-context.md
(Behaviors, Settings), interaction.md (Click), the designs whose config items are reactions; the code mocks
`code/api/{spec,events,config}.ts`.

**Evidence**: the author, 2026-11-25: "it's not just "click behavior" .. its more or less any "functionality" of the
plugin: the plugin provides the events/behaviors .. and the "composable behaviors" wire them together"; then "yes, we
should have the first class behaviors that have the register/update/unregister semantics, and not "hardcoded
features" .. the features could still be an abstraction over the behaviors in a way."

**Options**: (a) keep features with config items (the designs as they are); (b) first-class behaviors: a behavior is a
runtime unit (`register`, `update(params)`, `unregister`) wiring a trigger (an event or a state) to an effect (a
command), with params, listed and toggled at runtime, its on/off and params preferences; a feature is a bundle of
models, commands and the behaviors it registers by default; the built-in reactions and the pointer bindings become
default behaviors, each replaceable by id.

**Recommendation**: (b), the author's. A design lane (BEHAVIORS, strong) amends composition.md, events.md,
plugin-context.md, interaction.md and the reacting designs and the code mocks, before wave 4 (HOVER's bindings, CMD's
keys, CANVAS's camera reactions build on it); wave 3's lanes keep any reaction behind one function.
