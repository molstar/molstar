/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The code catalog's rows, a part of it (plugin › Codes): Composition, the plugin, commands, history, security and persistence. Loaded lazily with the first report that needs a text
// (`../codes.ts`).

import type { StructCode } from '../errors.js';
import type { CodeEntry } from '../codes.js';

/** Composition and creation (plugin › Composition, plugin › Lifecycle). */
export const ComposeCodes = {
  'struct.compose.core-missing': {
    class: 'error',
    message: 'A spec needs the core feature first',
    when: 'creation: `core` is not the first feature',
  },
  'struct.compose.duplicate-id': {
    class: 'error',
    message: 'Two parts have the id "{id}"',
    when: 'creation: a feature or extension id twice (EC-12)',
  },
  'struct.compose.missing-dependency': {
    class: 'error',
    message: '"{id}" needs "{dependency}", which is not composed{add}',
    when: 'creation: a dependency absent (EC-12)',
  },
  'struct.compose.cycle': {
    class: 'error',
    message: 'Features depend on each other in a cycle: {ids}',
    when: 'creation: a dependency cycle (EC-12)',
  },
  'struct.compose.dependency-order': {
    class: 'issue',
    message: '"{dependency}" was moved before "{id}", which needs it',
    when: 'creation: a dependency later in the list (a warning)',
  },
  'struct.compose.unknown-override': {
    class: 'error',
    message: 'No part "{id}" to override',
    when: 'creation: an override of an id nothing registers (EC-221)',
  },
  'struct.compose.override-conflict': {
    class: 'error',
    message: 'The command "{id}" is overridden through "{a}" and "{b}"',
    when: 'creation: two overrides name one command under two parts',
  },
  'struct.compose.assets-outside-policy': {
    class: 'error',
    message: '"{id}" gives a read seam after the read policy: it would read around it',
    when: "creation: a built-in's `assets` listed after the security feature's",
  },
  'struct.compose.policy-not-built-in': {
    class: 'error',
    message: 'The read policy "{id}" must be a built-in feature',
    when: 'creation: the security feature as an extension or a lazy part (it would read unjudged)',
  },
  'struct.compose.invalid-options': {
    class: 'error',
    message: '"{id}" options: {problem}',
    when: "`Feature.with(options)`: options its params refuse; a behavior's override with params its params refuse",
  },
  'struct.compose.invalid-config': {
    class: 'error',
    message: '`config.{path}` must be {needed}',
    when: 'creation: a `config.history.limit` that is no whole number, or below 0',
  },
  'struct.compose.duplicate-settings-area': {
    class: 'error',
    message: 'Two features give the settings area "{area}"',
    when: 'creation',
  },
  'struct.compose.duplicate-model': {
    class: 'error',
    message: 'Two features give the model "{name}"',
    when: 'creation: a model name twice',
  },
  'struct.compose.duplicate-area': {
    class: 'error',
    message: 'The command area "{area}" is declared by "{a}" and "{b}"',
    when: "creation: two extensions' command areas (an id, a stub's `areas`) are one",
  },
  'struct.compose.duplicate-word': {
    class: 'error',
    message: 'A word is taken: {problem}',
    when: "creation, a mount or `targets.addWords`: a word that a language, Mol*'s keywords or another part has",
  },
  'struct.compose.invalid-word': {
    class: 'error',
    message: 'A word that cannot be added: {problem}',
    when: 'creation, a mount or `targets.addWords`: a word of no known form, or whose own text does not read',
  },
  'struct.compose.duplicate-command': {
    class: 'error',
    message: 'The command "{id}" is registered by "{a}" and "{b}"',
    when: 'creation: a command id twice, naming both owners (EC-12)',
  },
  'struct.compose.feature-failed': {
    class: 'error',
    message: '"{id}" could not be created: {message}',
    when: 'creation: a feature’s models, commands or init threw; what was made is disposed (EC-241)',
  },
} as const satisfies Record<StructCode, CodeEntry>;

/** The engine and its views (plugin › Engine, plugin › Errors, plugin › Lifetime). */
export const EngineCodes = {
  'struct.compose.engine-conflict': {
    class: 'error',
    message: "Parts '{a}' and '{b}' set the engine's {what} differently",
    when: 'creation: two parts list one behavior or config item with other values',
  },
  'struct.compose.engine-refused': {
    class: 'error',
    message: "Part '{part}' lists the engine's {what}: {why}",
    when: 'creation: a part lists an engine behavior the plugin does itself (the canvas highlight and select)',
  },
  'struct.engine.init-failed': {
    class: 'error',
    message: 'The engine could not be created',
    when: 'creation: the engine’s `init()` threw (its message as detail)',
  },
  'struct.engine.error': {
    class: 'issue',
    message: 'The engine reported an error: {error}',
    when: 'an engine error log line (its message as detail)',
  },
  'struct.engine.cell-failed': {
    class: 'issue',
    message: 'A step of the data failed',
    when: 'an engine cell that failed (its error as detail)',
  },
  'struct.view.unsupported': {
    class: 'error',
    message: 'At most {max} views can be attached',
    when: '`attachCanvas` past `config.views.max`, or an id attached already',
  },
  'struct.view.create-failed': {
    class: 'error',
    message: 'The canvas could not be made',
    when: '`attachCanvas`: the host’s canvas threw',
  },
  'struct.view.nothing-drawn': {
    class: 'issue',
    message: '<{element}> is {size} px, so nothing is drawn: give it a {side}',
    when: 'the canvas’s element has no width or height as it is made (the host’s words, `CanvasHostCreateOptions.warn`)',
  },
  'struct.view.attach-failed': {
    class: 'error',
    message: 'The canvas could not be attached',
    when: '`attachCanvas`: the engine refused the canvas',
  },
} as const satisfies Record<StructCode, CodeEntry>;

/** The plugin's lifetime and settle (plugin › Lifecycle, plugin › Settle). */
export const PluginCodes = {
  'struct.plugin.disposed': {
    class: 'failed',
    message: 'The plugin is disposed',
    when: 'a run after `dispose`',
  },
  'struct.plugin.settle-timeout': {
    class: 'error',
    message: 'Not settled after {ms} ms: {pending}',
    when: '`settle` past its timeout, naming what is pending',
  },
  'struct.plugin.clock-paused': {
    class: 'issue',
    message: 'The clock draws no frames: settle does not wait for one',
    when: '`settle` with a frame asked for on a paused clock: told once per pause, the frame not waited for',
  },
} as const satisfies Record<StructCode, CodeEntry>;

/** The runner (plugin › Commands). */
export const CommandCodes = {
  'struct.command.effect': {
    class: 'issue',
    message: '"{id}" is a {effect} command but changed the document',
    when: 'development builds: a `view`, `transient`, `read` or `output` run changed what a commit changes',
  },
  'struct.command.restore-failed': {
    class: 'issue',
    message: '"{id}" could not put the document back: {reason}',
    when: 'a `restores` run whose checkpoint failed to restore',
  },
  'struct.command.scope-widened': {
    class: 'failed',
    message: 'A run reading as "{from}" cannot read as "{to}"',
    when: "`runs.narrow` to a scope that reads more than the lane run's, or outside a lane run",
  },
  'struct.command.outer-run': {
    class: 'blocked',
    message:
      '"{id}" would wait for the command this function is of, which waits for the function: use the `plugin` it is given',
    when: "the page's own plugin run or grouped inside an added function, before its first `await`",
  },
  'struct.command.needs-missing': {
    class: 'blocked',
    message: '"{id}" needs {needs}',
    when: 'a need of the command is not composed (`data`: the needs)',
  },
  'struct.command.nothing-loaded': {
    class: 'blocked',
    message: 'Nothing is loaded.',
    when: "a command needing a loaded structure (`needs: ['loaded-structure']`) while none is (EC-6)",
  },
  'struct.load.missed': {
    class: 'blocked',
    message: '{label} could not be loaded, so {nothing}. Name a structure to change another.',
    when: 'a run that names no structure waited for a load that failed or was stopped (`data`: `{ load }`)',
  },
} as const satisfies Record<StructCode, CodeEntry>;

/** Undo and redo (plugin › History). */
export const HistoryCodes = {
  'struct.history.nothing-to-undo': {
    class: 'blocked',
    message: 'Nothing to undo',
    when: '`history.undo` with no step',
  },
  'struct.history.nothing-to-redo': {
    class: 'blocked',
    message: 'Nothing to redo',
    when: '`history.redo` with nothing undone',
  },
  'struct.history.not-in-history': {
    class: 'not-found',
    message: 'That step is not in the history',
    when: '`history.go` to an unknown step',
  },
  'struct.history.latest': {
    class: 'blocked',
    message: 'That is the latest step',
    when: '`history.go` to the step already latest',
  },
  'struct.history.too-old': {
    class: 'blocked',
    message: 'Too old to undo',
    when: 'a step past the kept checkpoints (`config.history.limit`, EC-131)',
  },
  'struct.history.unsafe': {
    class: 'blocked',
    message: 'Changed outside the history: cannot undo',
    when: 'a step before a change outside commands (EC-133)',
  },
  'struct.history.checkpoints-dropped': {
    class: 'issue',
    message: 'Undo keeps the last {kept} steps: the scene is large',
    when: 'the checkpoints past `config.history.maxCheckpointBytes`, said once (EC-132)',
  },
  'struct.history.not-restored': {
    class: 'issue',
    message: 'Not brought back: {what}',
    when: 'an undo, a redo or the rollback of a failed run whose cells were not all made again (a file not read)',
  },
  'struct.history.archive-dropped': {
    class: 'issue',
    message: 'Undo no longer holds the files of an opened archive: they are too large',
    when: 'the archives only undo holds past `config.history.maxCheckpointBytes`: the oldest goes',
  },
  'struct.history.slow-step': {
    class: 'issue',
    message: 'Undoing "{label}" took {ms} ms',
    when: 'a restore past `config.history.applyBudgetMs`',
  },
} as const satisfies Record<StructCode, CodeEntry>;

/** The read policy, bounds and links (plugin › Security; plugin › Commands › Links). */
export const SecurityCodes = {
  'struct.security.location-refused': {
    class: 'issue',
    message: '{location}: {reason}',
    when: 'a read the policy refuses (scheme, host, private network, a body from a file): an issue on its source',
  },
  'struct.security.host-unconfirmed': {
    class: 'issue',
    message: 'The host {host} is not confirmed',
    when: "a file's host outside the list, before the prompt's Allow once, or after its Cancel (EC-282)",
  },
  'struct.security.bound-exceeded': {
    class: 'issue',
    message: '{what}: {size}, more than {bound}',
    when: 'a size a file sets past its bound, a read past its time or size (EC-280, EC-287)',
  },
  'struct.security.link-refused': {
    class: 'failed',
    message: 'runs `{id}`: not allowed from a description',
    when: 'a `link` run of a command not flagged safe, or past `config.security.linkCommands` (EC-284); a `url`, `file` or `link` run of an output',
  },
  'struct.security.redirect-refused': {
    class: 'issue',
    message: 'A redirect to a refused location: {reason}',
    when: 'a redirect hop judged as a new read and refused (EC-283)',
  },
  'struct.security.credentials-refused': {
    class: 'issue',
    message: 'A location with credentials in it is not read',
    when: 'a location with a user or a password (EC-288)',
  },
} as const satisfies Record<StructCode, CodeEntry>;

/** The stores and the settings (plugin › Persistence). */
export const PersistenceCodes = {
  'struct.storage.unavailable': {
    class: 'failed',
    message: 'This browser does not keep data now',
    when: 'a save to storage when nothing can be kept; a storage that throws (said once, the visit in memory, EC-243)',
  },
  'struct.storage.full': {
    class: 'failed',
    message: 'Not kept: {store} holds {taken}',
    when: 'a save past its store budget or a full storage (EC-291); a preference past its budget (a warning)',
  },
  'struct.storage.dropped': {
    class: 'issue',
    message: 'The kept {store} are not read; the defaults are used',
    when: 'a kept value of a newer or unknown version, or one whose migration threw (EC-290)',
  },
  'struct.storage.confirm-required': {
    class: 'invalid',
    message: 'Forget everything asks first: run it with confirm',
    when: '`storage.clear` run without `confirm` (its check refuses, `field: confirm`)',
  },
  'struct.storage.no-items': {
    class: 'invalid',
    message: '{store} keeps no items to forget by id',
    when: '`storage.forget` of a preference store (settings, keymap, layout) with an `id` (its check refuses, `field: id`)',
  },
  'struct.settings.invalid': {
    class: 'invalid',
    message: 'Unknown settings area or value: {problem}',
    when: '`settings.set` with an unknown area, name or a value out of range (EC-246)',
  },
  'struct.settings.dropped': {
    class: 'issue',
    message: 'The kept {area} settings no longer fit; the defaults are used',
    when: 'a kept area its params refuse, at load',
  },
} as const satisfies Record<StructCode, CodeEntry>;
