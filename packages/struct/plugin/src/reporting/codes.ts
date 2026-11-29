/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The code catalog (plugin › Codes): every specific code the plugin raises, by area, with the result class it comes
// with (`issue` for a log entry that is no run's result), its message and when. A test reads the sources: every code
// they raise is here, and every row here is raised by a test (plugin › Reporting › Codes). Each area's lane adds its
// rows to `StructCodeCatalog` at its merge.

import type { RunErrorCode } from '@molstar/ui/commands/types';
import type { StructCode } from './errors.js';

export interface CodeEntry {
  /** The result class a run ends with, or `issue` (a log entry), or `error` (creation and `settle` reject). */
  readonly class: RunErrorCode | 'issue' | 'error';
  /** The message, `{…}` for what it names. */
  readonly message: string;
  readonly when: string;
}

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
    message: '"{id}" needs "{dependency}", which is not composed',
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
    message: 'The engine reported an error',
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
    when: 'a `link` run of a command not flagged safe, or past `config.security.linkCommands` (EC-284)',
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

/** The scene, its structures, components, representations, camera and properties (plugin › Scene, plugin › Properties). */
export const SceneCodes = {
  'struct.scene.not-found': {
    class: 'not-found',
    message: 'No {what} "{ref}"',
    when: 'a scene command names a node that is not there, or not of its kind',
  },
  'struct.target.unreadable': {
    class: 'invalid',
    message: '"{text}" is not a keyword, a node or a MolScript query',
    when: 'a component reads text it cannot read without the target reader',
  },
  'struct.target.unknown-keyword': {
    class: 'invalid',
    message: 'No keyword "{keyword}"',
    when: 'a target names a keyword no component type has',
  },
  'struct.target.cannot-combine': {
    class: 'invalid',
    message: '"{keyword}" cannot be combined',
    when: 'a combination of a keyword with no query',
  },
  'struct.target.no-structure': {
    class: 'failed',
    message: 'No structure to apply it to',
    when: 'a target with no current structure (F-STRUCT-8)',
  },
  'struct.target.not-found': {
    class: 'not-found',
    message: 'The target selects nothing',
    when: 'a target that selects nothing where atoms are needed: a selection, a focus, a camera move (F-SEL-4)',
  },
  'struct.component.no-target': {
    class: 'invalid',
    message: 'Nothing to modify by',
    when: '`component.modify` without a target',
  },
  'struct.structure.no-assembly': {
    class: 'invalid',
    message: '"{label}" has no assembly "{id}"',
    when: '`structure.set-assembly` of an id the model lacks (`data.assemblies`)',
  },
  'struct.structure.no-hierarchy': {
    class: 'invalid',
    message: 'No hierarchy preset "{id}"',
    when: '`structure.apply-hierarchy` with a preset the engine lacks, or a structure without a trajectory',
  },
  'struct.structure.no-model': {
    class: 'invalid',
    message: '"{label}" has no model {index}',
    when: '`structure.set-model` past the trajectory',
  },
  'struct.structure.no-models': {
    class: 'failed',
    message: '"{label}" has one model',
    when: '`structure.set-model` of a structure with no trajectory of models',
  },
  'struct.structure.no-symmetry': {
    class: 'invalid',
    message: '"{label}" has no "{symmetry}"',
    when: '`structure.set-symmetry` of a kind its model does not offer',
  },
  'struct.structure.no-bonds': {
    class: 'invalid',
    message: 'No bonds "{provider}" for "{label}"',
    when: '`structure.set-bonds` of a provider not composed or not applicable (`data.providers`)',
  },
  'struct.structure.no-unit-cell': {
    class: 'failed',
    message: '"{label}" has no unit cell',
    when: '`structure.show-unit-cell` of a model without a cell',
  },
  'struct.representation.unknown-type': {
    class: 'invalid',
    message: 'No representation type "{type}"',
    when: '`representation.set` of a type not composed',
  },
  'struct.representation.no-path': {
    class: 'invalid',
    message: 'No param "{path}"',
    when: '`representation.update` of a path its params lack',
  },
  'struct.view.none': {
    class: 'blocked',
    message: 'No view is attached',
    when: 'a camera command headless',
  },
  'struct.view.not-found': {
    class: 'not-found',
    message: 'No view "{view}"',
    when: 'a camera command naming a view other than the one there is',
  },
  'struct.properties.failed': {
    class: 'issue',
    message: '"{label}" failed: {message}',
    when: 'a custom property that failed to compute or fetch (EC-262)',
  },
  'struct.properties.unknown': {
    class: 'issue',
    message: 'No property "{id}"',
    when: 'a property no provider registers',
  },
  'struct.properties.not-applicable': {
    class: 'issue',
    message: '"{label}" does not apply to "{structure}"',
    when: 'a property its provider refuses for that structure',
  },
  'struct.properties.no-structure': {
    class: 'issue',
    message: 'No structure "{ref}"',
    when: 'a property asked of a structure that is not there',
  },
} as const satisfies Record<StructCode, CodeEntry>;

/** Presets, themes, layers and the look (plugin › Presets, plugin › Themes). */
export const LookCodes = {
  'struct.preset.unknown': {
    class: 'invalid',
    message: 'No preset "{id}"',
    when: '`structure.apply-preset` of an id the registry lacks',
  },
  'struct.preset.not-applicable': {
    class: 'invalid',
    message: '{reason}',
    when: 'a preset whose `applies` refuses a structure (its reason), a hierarchy preset on a loaded structure',
  },
  'struct.preset.wrapped': {
    class: 'failed',
    message: '"{id}" is an engine preset: it applies for real, with no preview',
    when: 'a build or a dry run of a wrapped preset',
  },
  'struct.preset.failed': {
    class: 'failed',
    message: 'The preset failed: {message}',
    when: 'a preset whose build or apply threw (nothing is left changed)',
  },
  'struct.preset.missing-type': {
    class: 'issue',
    message: 'No representation type "{type}": skipped',
    when: 'a preset naming a representation type not composed (a warning)',
  },
  'struct.preset.missing-theme': {
    class: 'issue',
    message: 'No color theme "{name}": the representation\'s default is used',
    when: "a preset naming a color theme not composed (auto's quality theme without its extension; a warning)",
  },
  'struct.preset.no-title': {
    class: 'invalid',
    message: 'A saved preset needs a title',
    when: '`preset.save-current` with an empty title',
  },
  'struct.preset.not-kept': {
    class: 'issue',
    message: 'Not kept (no query to write them as): {labels}',
    when: '`preset.save-current` of components whose targets do not generalize (info)',
  },
  'struct.preset.not-saved': {
    class: 'not-found',
    message: 'No saved preset "{id}" of yours',
    when: '`preset.remove-saved` of an app preset or an unknown one',
  },
  'struct.theme.unknown': {
    class: 'invalid',
    message: 'No color theme "{name}"',
    when: '`color-by` or a preview of a theme not composed',
  },
  'struct.theme.not-applicable': {
    class: 'invalid',
    message: '"{label}" does not apply here',
    when: '`color-by` of a theme that applies to none of the target structures (`data.field`), an annotation the structure lacks (EC-310)',
  },
  'struct.theme.no-representation': {
    class: 'failed',
    message: 'Nothing shown there to color',
    when: '`color-by` of a target with no representation',
  },
  'struct.theme.bad-palette': {
    class: 'invalid',
    message: 'No palette "{palette}"',
    when: '`set-palette` of an unknown name or a list with a non-color',
  },
  'struct.layer.bad-value': {
    class: 'invalid',
    message: 'A {kind} layer value is {what}',
    when: 'a layer value of the wrong kind (a color, 0 to 1, a material, clipping groups, `clear`)',
  },
  'struct.layer.not-found': {
    class: 'not-found',
    message: 'No style layer "{ref}"',
    when: 'a layer command naming a layer that is not there',
  },
  'struct.layer.many': {
    class: 'issue',
    message: '{count} style layers on "{label}": many layers slow updates',
    when: 'past `config.themes.layers.maxPerStructure` (a warning, never a refusal)',
  },
  'struct.look.bad-value': {
    class: 'invalid',
    message: '{problem}',
    when: '`look.set` with an unknown key or a value its param refuses (`data.field`)',
  },
} as const satisfies Record<StructCode, CodeEntry>;

/** The session and its story (plugin › Session). */
export const SessionCodes = {
  'struct.session.source': {
    class: 'invalid',
    message: 'One source, not {sources}',
    when: '`session.open` with no source or two (EC-246 style: the field names one)',
  },
  'struct.session.unsupported': {
    class: 'invalid',
    message: '{what} is not here yet',
    when: '`session.save` to storage, `session.open` from storage or a server (slice-2)',
  },
  'struct.session.bad-thumbnail': {
    class: 'invalid',
    message: 'A thumbnail is a PNG data URL of at most {maxBytes} bytes',
    when: '`session.save`',
  },
  'struct.session.unknown-level': {
    class: 'invalid',
    message: 'No level "{level}"',
    when: 'a save or a step naming a level the session has not',
  },
  'struct.session.not-a-session': {
    class: 'failed',
    message: 'Not a session: {why}',
    when: 'open: the bytes are no session, v5 session or archive of one; nothing changes',
  },
  'struct.session.newer': {
    class: 'failed',
    message: 'A session of version {version}: this viewer reads {ours}',
    when: 'open: a newer major version; nothing changes',
  },
  'struct.session.invalid': {
    class: 'failed',
    message: 'The session is not valid: {first}',
    when: 'open: an error other than an unknown kind (a duplicate id across the data level, a bad cell value); nothing changes',
  },
  'struct.session.nothing-made': {
    class: 'failed',
    message: 'Nothing in the session could be made',
    when: 'open: every cell a placeholder (held files live only in the archive form)',
  },
  'struct.session.too-large': {
    class: 'failed',
    message: 'The held files are {bytes} bytes, more than {max}',
    when: 'save: an archive past `config.session.maxHeldBytes`, naming the largest files',
  },
  'struct.session.confirm-required': {
    class: 'invalid',
    message: 'Clearing removes everything loaded: run it with confirm',
    when: '`session.clear` without `confirm` while something is loaded',
  },
  'struct.session.unknown-kind': {
    class: 'issue',
    message: '"{kind}" is not in this composition: kept as a placeholder',
    when: 'open: a kind the composition lacks (its subtree kept, saved back unchanged); save: a transformer id that is no kind',
  },
  'struct.session.missing-asset': {
    class: 'issue',
    message: 'A file this session reads is not in it',
    when: 'open: a held file missing (a tree form, an input not saved): the cell a placeholder',
  },
  'struct.session.cell-failed': {
    class: 'issue',
    message: "'{label}' could not be made",
    when: 'open: a cell failed to build; the open goes on',
  },
  'struct.session.unknown-behavior': {
    class: 'issue',
    message: 'A behavior this session sets is not in this composition',
    when: 'open: a behavior setting for a behavior not composed',
  },
  'struct.session.stale-step': {
    class: 'issue',
    message: 'The step "{key}" no longer applies to its base: retake it',
    when: 'open: a step whose patch does not apply to its base',
  },
  'struct.session.not-held': {
    class: 'issue',
    message: 'Held files are not in a tree',
    when: 'save: the tree form with held files (they reopen only from an archive)',
  },
  'struct.session.unsaved-input': {
    class: 'issue',
    message: '{n} inputs not saved: re-supplied on open',
    when: 'save: inputs saved "not saved" (`config.session.unsavedInputs`)',
  },
  'struct.session.param-dropped': {
    class: 'issue',
    message: 'A param of "{kind}" is not a value',
    when: 'save: a param that is a function (an engine bug where it is a default)',
  },
  'struct.session.v5.unknown-transformer': {
    class: 'issue',
    message: 'Cells of transformers this composition lacks were dropped: {list}',
    when: 'v5: transformer ids no translator claims, with counts',
  },
  'struct.session.v5.missing-asset': {
    class: 'issue',
    message: 'The file "{name}" is not in this session',
    when: 'v5: a file asset of a `.molj`, or one an archive lacks',
  },
  'struct.session.v5.partial-camera': {
    class: 'issue',
    message: 'The camera lacks {fields}: the defaults used',
    when: 'v5: a camera with missing fields',
  },
  'struct.session.v5.dropped': {
    class: 'issue',
    message: '{what} is not kept',
    when: 'v5: focus, selection bundles, host state no translator reads',
  },
  'struct.snapshot.not-found': {
    class: 'failed',
    message: 'No step "{key}"',
    when: 'a snapshot command naming a key not in the story',
  },
  'struct.snapshot.none': {
    class: 'blocked',
    message: 'No steps in the story',
    when: 'a snapshot command that needs a step, with none',
  },
  'struct.snapshot.nothing-removed': {
    class: 'blocked',
    message: 'Nothing to restore',
    when: '`snapshot.restore-removed` with no removal',
  },
  'struct.snapshot.invalid-key': {
    class: 'failed',
    message: '"{key}" is not a key',
    when: '`snapshot.set-key` to a word that is no id',
  },
  'struct.snapshot.key-taken': {
    class: 'failed',
    message: 'A step "{key}" is there already',
    when: '`snapshot.set-key` to a key another step has',
  },
  'struct.snapshot.invalid-duration': {
    class: 'invalid',
    message: 'A duration is a number of milliseconds, or null',
    when: '`snapshot.set-duration` with a negative or non-number `ms`',
  },
  'struct.snapshot.confirm-required': {
    class: 'invalid',
    message: 'Clearing the story removes every step: run it with confirm',
    when: '`snapshot.clear` without `confirm` while steps exist',
  },
  'struct.session.request-dropped': {
    class: 'issue',
    message: "A URL's request headers or body are not saved",
    when: 'save: a URL asset with headers or a body, `config.session.keepRequestHeaders` off',
  },
  'struct.session.v5.unknown-behavior': {
    class: 'issue',
    message: 'Settings of behaviors this viewer lacks were dropped: {ids}',
    when: 'v5: behavior cells of transformers this process does not know',
  },
  'struct.session.v5.unknown-link': {
    class: 'issue',
    message: 'Links and on-load commands this viewer cannot run stay text: {ids}',
    when: 'v5: a description link or on-load command whose command is not registered',
  },
  'struct.snapshot.on-load-failed': {
    class: 'issue',
    message: 'The step "{key}" runs `{id}` on load: {message}',
    when: 'a step shown whose on-load command (run as `link`) failed or was refused',
  },
  'struct.snapshot.link-failed': {
    class: 'issue',
    message: 'A link to "{key}" runs `{id}`: {message}',
    when: "a visual's link command (run as `link`) failed or was refused",
  },
  'struct.snapshot.apply-failed': {
    class: 'issue',
    message: 'The step "{key}" could not be shown: {message}',
    when: 'playback: a step failed to show; playback stops',
  },
  'struct.audio.unsupported': {
    class: 'blocked',
    message: 'No media player: audio plays where the host gives one',
    when: '`audio.*` with no media port (`options.media`; headless, EC-366)',
  },
  'struct.audio.no-source': {
    class: 'failed',
    message: 'No audio to play',
    when: '`audio.toggle` without `src` while no audio is open',
  },
  'struct.audio.failed': {
    class: 'failed',
    message: 'The audio could not be played: {message}',
    when: "`audio.play`, `audio.toggle`: the media port's player refused to play (the host's autoplay rule, an unplayable source)",
  },
} as const satisfies Record<StructCode, CodeEntry>;

/** Targets, the selection, focus and measurements (plugin › Targets, plugin › Selection, plugin › Focus). */
export const SelectionCodes = {
  'struct.target.invalid-query': {
    class: 'invalid',
    message: '{language} query at {offset}: {error}',
    when: 'query text that does not compile, explained with its position and never run (EC-5)',
  },
  'struct.target.unknown-language': {
    class: 'invalid',
    message: 'No query language "{language}" is composed',
    when: 'a query in a language no composed feature brings',
  },
  'struct.target.ambiguous': {
    class: 'invalid',
    message: 'It selects atoms in {count} structures: name one',
    when: 'a target meant for one structure resolving in several (`config.targets.ambiguous`: `ask`), on `target`',
  },
  'struct.selection.empty': {
    class: 'invalid',
    message: 'Select something first',
    when: 'the live selection read where it is empty: named, made a component, measured (EC-70)',
  },
  'struct.selection.no-addition': {
    class: 'invalid',
    message: 'No picked part {n}',
    when: '`selection.move-addition` past the additions',
  },
  'struct.selection.bad-level': {
    class: 'invalid',
    message: 'A level of another kind',
    when: '`selection.set-granularity` or a part picked at a level its kind has not (a volume: cell, segment, whole volume)',
  },
  'struct.selection.bad-part': {
    class: 'invalid',
    message: 'A part past its data',
    when: 'a `NodePart` naming cells, segments, groups, particles or instances past what its node has',
  },
  'struct.selection.no-history': {
    class: 'invalid',
    message: 'No earlier selection',
    when: '`selection.previous` or `.restore` past the history',
  },
  'struct.selection.no-named': {
    class: 'not-found',
    message: 'No named selection "{name}"',
    when: '`selection.apply-named` or `.remove-named` of a name not saved',
  },
  'struct.focus.surroundings-failed': {
    class: 'issue',
    message: 'The focus surroundings could not be drawn: {message}',
    when: 'a focus surroundings draw failed',
  },
  'struct.focus.none': {
    class: 'invalid',
    message: 'Nothing is focused',
    when: '`focus.keep`, a `focus` target or `focus.again` with nothing to focus',
  },
  'struct.measurement.needs-atoms': {
    class: 'invalid',
    message: 'A {kind} needs {n} atoms',
    when: 'a measurement whose points are not single atoms, or too few added to the selection (F-MEAS-1)',
  },
  'struct.measurement.no-option': {
    class: 'invalid',
    message: '{what} has no option {options}',
    when: "`measurement.set-options` with an option the measurement's kind has not (`MeasureStyleKeys`)",
  },
  'struct.measurement.bad-value': {
    class: 'invalid',
    message: '"{field}" takes {allowed}',
    when: '`measurement.set-options` with a value its definition refuses (a number out of range, a color that is not one)',
  },
  'struct.measurement.failed': {
    class: 'failed',
    message: 'The {kind} could not be made: {reason}',
    when: "the engine's measurement update failed (a label with no font in Node)",
  },
} as const satisfies Record<StructCode, CodeEntry>;

/** Behaviors (plugin › Behaviors). */
export const BehaviorCodes = {
  'struct.behavior.params-failed': {
    class: 'issue',
    message: '"{id}" is off: its params could not be read ({message})',
    when: 'a behavior’s params from the engine failed',
  },
  'struct.behavior.threw': {
    class: 'issue',
    message: '"{id}" stopped: {message}',
    when: 'a behavior threw in `register`, `update` or a handler: unregistered, listed `failed` (EC-382)',
  },
  'struct.behavior.undeclared-trigger': {
    class: 'issue',
    message: '"{id}" opened {trigger}, which it does not declare',
    when: 'a behavior opened a trigger it did not declare: listed `failed` (EC-389)',
  },
  'struct.behavior.duplicate-id': {
    class: 'invalid',
    message: 'A behavior "{id}" is registered already (by {owner})',
    when: '`behavior.register` of an id registered (EC-388)',
  },
  'struct.behavior.unknown': {
    class: 'invalid',
    message: 'No behavior "{id}"',
    when: '`behavior.update`, `.set-enabled`, `.unregister` or `.reset` of an id not registered (`field: id`)',
  },
  'struct.behavior.invalid': {
    class: 'invalid',
    message: 'The params of "{id}": {problem}',
    when: '`behavior.update` or `.register` with params its params refuse, naming the field (EC-388)',
  },
  'struct.behavior.depth': {
    class: 'issue',
    message: 'Behaviors stopped {depth} runs deep from one occurrence: {ids}',
    when: 'a chain of behaviors past `config.behaviors.maxDepth` (EC-387)',
  },
  'struct.behavior.conflict': {
    class: 'issue',
    message: 'Behaviors {ids} all took {what}',
    when: 'two gesture behaviors took one gesture: both ran, said once (EC-383)',
  },
  'struct.behavior.shadowed': {
    class: 'issue',
    message: '"{id}" does not get {key}: "{by}" takes it first',
    when: 'a key behavior shadowed by one in a nearer scope or earlier, said once (EC-383)',
  },
  'struct.behavior.listener-threw': {
    class: 'issue',
    message: 'A listener of {kind} threw: {message}',
    when: "a host's listener threw: the others still hear it",
  },
} as const satisfies Record<StructCode, CodeEntry>;

/** The canvas, the camera and the image path (plugin › Canvas). */
export const CanvasCodes = {
  'struct.canvas.unknown-item': {
    class: 'invalid',
    message: 'No look item "{item}"',
    when: '`canvas.set`',
  },
  'struct.export.bad-size': {
    class: 'invalid',
    message: 'No image size "{size}"',
    when: '`export.image`: size',
  },
  'struct.export.too-large': {
    class: 'invalid',
    message: '{width} × {height} is past the bound of {maxPixels} pixels',
    when: '`export.image`: maxPixels',
  },
  'struct.export.bad-crop': {
    class: 'invalid',
    message: 'A crop is a box inside the frame, at least {minPx} px a side',
    when: '`export.image`: crop',
  },
  'struct.export.untileable': {
    class: 'invalid',
    message: 'A tiled image cannot draw {off}',
    when: '`export.image`: tiled, refuse',
  },
  'struct.export.busy': {
    class: 'blocked',
    message: 'An image is being exported',
    when: '`export.image`: queue refuse',
  },
  'struct.export.effects-off': {
    class: 'issue',
    message: 'Turned off for a tiled image: {off}',
    when: 'a tiled `export.image`',
  },
  'struct.export.format-unsupported': {
    class: 'failed',
    message: 'No {format} encoder here: use png or rgba',
    when: '`export.image`: no encoder',
  },
  'struct.export.skipped': {
    class: 'issue',
    message: 'Left out {label}: {reason}',
    when: '`export.models`',
  },
  'struct.export.nothing': {
    class: 'failed',
    message: 'Nothing could be exported: {reasons}',
    when: '`export.models`',
  },
  'struct.session.no-server': {
    class: 'blocked',
    message: 'No state server is set (config.session.stateServer)',
    when: '`session.upload`',
  },
  'struct.session.insecure-server': {
    class: 'blocked',
    message: 'The state server is not https',
    when: '`session.upload`',
  },
  'struct.session.upload-failed': {
    class: 'failed',
    message: 'The state server answered {status}',
    when: '`session.upload`',
  },
  'struct.session.not-json': {
    class: 'invalid',
    message: 'This state is binary (a large column): save it as a file instead',
    when: '`session.upload`',
  },
} as const satisfies Record<StructCode, CodeEntry>;

/** Loading and trajectories (plugin › Loading). */
export const DataCodes = {
  'struct.data.source': {
    class: 'invalid',
    message: 'One source: {problem}',
    when: 'a load with no source or two (EC-244): the field names the one at fault',
  },
  'struct.data.unknown-format': {
    class: 'failed',
    message: 'No reader for {what}: the known formats are {formats}',
    when: 'a format given that is not registered, or one neither the extension nor the content tells (EC-52, EC-55)',
  },
  'struct.data.lazy-format': {
    class: 'failed',
    message: '{format} is read by "{owner}", which could not load: {why}',
    when: "a file of a lazy part's format whose owner the extension host could not load (EC-54, EC-220)",
  },
  'struct.data.unknown-source': {
    class: 'invalid',
    message: 'No database "{source}": {known}',
    when: '`data.load-entry` with a source `config.data.entries` lacks (`field: source`)',
  },
  'struct.data.no-hierarchy': {
    class: 'failed',
    message: 'No hierarchy preset "{id}": {ids}',
    when: 'a structure load naming a hierarchy preset the loads do not build',
  },
  'struct.data.not-a-model': {
    class: 'failed',
    message: '{format} is not a model or a topology',
    when: "`data.load-trajectory` whose model's format reads neither",
  },
  'struct.data.not-coordinates': {
    class: 'failed',
    message: '{format} is not coordinates',
    when: "`data.load-trajectory` whose coordinates' format is not a coordinates format",
  },
  'struct.data.load-failed': {
    class: 'failed',
    message: 'The load failed: {message}',
    when: 'a command a load composes failed without a specific code',
  },
  'struct.data.unknown-provider': {
    class: 'invalid',
    message: 'No provider "{provider}": {known}',
    when: "`data.load-entry` with a provider its source's templates lack (`field: provider`)",
  },
  'struct.data.bad-id': {
    class: 'invalid',
    message: 'Not an entry id: "{id}" (letters, digits, _ . - only)',
    when: "`data.load-entry` with an id that would change the template's path, query or host (`field: ids`)",
  },
  'struct.data.no-trajectory': {
    class: 'issue',
    message: '{source} entries load one by one: as a trajectory reads mmCIF only',
    when: '`data.load-entry` with `asTrajectory` on a source not of mmCIF files (a warning; each entry loaded alone)',
  },
  'struct.data.origin-refused': {
    class: 'failed',
    message: 'An engine load action is not offered to a {origin} run',
    when: '`data.run-action` from a `url`, `file` or `link` origin: an engine action may read around the read policy',
  },
  'struct.data.chunk-failed': {
    class: 'failed',
    message: 'The loader could not be fetched: {message}',
    when: "the loads' lazy chunk failed to load; the next load fetches it again",
  },
  'struct.data.unknown-action': {
    class: 'failed',
    message: 'No load action "{action}": {known}',
    when: "`data.run-action` naming no engine action of the tree's root",
  },
  'struct.data.unsupported-file': {
    class: 'issue',
    message: '{name}: {format} files do not open here yet',
    when: '`data.load-files` with a SeqViewSpec, a script, or a format whose command is not composed; the rest load',
  },
  'struct.data.sessions-dropped': {
    class: 'issue',
    message: 'Opened {name} only: a session replaces what is loaded',
    when: '`data.load-files` with several sessions: the first opens (EC-56)',
  },
  'struct.data.mvs-dropped': {
    class: 'issue',
    message: 'Opened {name} only: {count} more MolViewSpec files not opened',
    when: '`data.load-files` with several MolViewSpec files and `config.files.mvsMultiple: first`',
  },
  'struct.mvs.names-missing': {
    class: 'issue',
    message: 'Drawn with the defaults: this viewer has no {names}',
    when: 'a MolViewSpec names a theme the plugin cannot register',
  },
  'struct.mvs.invalid': {
    class: 'failed',
    message: 'Not a MolViewSpec: {message}',
    when: '`data.load-mvs` of data that is not MolViewSpec JSON, or a document whose snapshot fails validation (EC-58)',
  },
  'struct.svs.invalid': {
    class: 'failed',
    message: 'Not a SeqViewSpec: {message}',
    when: '`data.load-svs` of data that is neither a SeqViewSpec tree nor a readable `.seqx` archive (F-LOAD-8)',
  },
  'struct.svs.issue': {
    class: 'issue',
    message: '{code}: {message}',
    when: "a loaded SeqViewSpec's own issue (Seq*'s code and message), an issue of the load (F-LOAD-8)",
  },
  'struct.sequence.unlinked': {
    class: 'issue',
    message: 'No loaded structure matches {names}: linked when one loads',
    when: 'a SeqViewSpec whose complexes match no loaded structure by entry id and chains (EC-59)',
  },
  'struct.sequence.track-failed': {
    class: 'issue',
    message: 'The track "{track}" is left out: {message}',
    when: 'an extension’s sequence track whose layer threw, or a band naming a track no part provides (a warning; EC-123)',
  },
  'struct.sequence.edit-refused': {
    class: 'failed',
    message: 'The sequence edit was not made: {message}',
    when: "a Seq* edit refused by Seq* (its step restored) or by the plugin's runner (the history busy)",
  },
  'struct.trajectory.no-frame': {
    class: 'failed',
    message: '{label} has no frame {frame}',
    when: '`trajectory.set-frame` past the frames',
  },
  'struct.trajectory.no-frames': {
    class: 'failed',
    message: '{label} has no frames to play',
    when: '`trajectory.play` of a structure with one frame (EC-110)',
  },
  'struct.trajectory.no-box': {
    class: 'failed',
    message: '{label} has no periodic box',
    when: '`trajectory.set-periodic` of a structure whose frames have no box',
  },
} as const satisfies Record<StructCode, CodeEntry>;

/** The interaction's (plugin › Interaction, plugin › Events › Bindings). */
export const InteractionCodes = {
  'struct.binding.missing-command': {
    class: 'issue',
    message: 'Pointer bindings skipped, their commands not composed: {bindings}',
    when: "a host's or a person's pointer bindings naming commands the composition lacks: one issue, again when the set changes (EC-390)",
  },
  'struct.pointer.hover-taken': {
    class: 'issue',
    message: '"{owner}" cannot take the hover: "{by}" has it',
    when: 'a second hover sink registered with the pointer input: refused, the first keeps it',
  },
  'struct.label.slow': {
    class: 'issue',
    message: 'Label line "{id}" over {budget} ms {times} times: off for this session',
    when: 'a label provider past `config.interaction.labels.budgetMs` three hovers in a row',
  },
  'struct.label.threw': {
    class: 'issue',
    message: 'The label line "{id}" failed: {message}',
    when: 'a label provider threw: its line is left out of that hover, said once per provider',
  },
} as const satisfies Record<StructCode, CodeEntry>;

/** The volumes' and the particle lists' (plugin › Volumes, plugin › Particles). */
export const VolumeCodes = {
  'struct.volume.too-large': {
    class: 'failed',
    message: '{label} is {size}, past {max}: stream it or load it whole',
    when: "`data.load-volume` of a map past `config.data.volume.maxBytes` without `mode: 'whole'` (EC-352)",
  },
  'struct.volume.not-a-volume': {
    class: 'failed',
    message: '{label} is {format}, not a map',
    when: '`data.load-volume` of a file whose format is not a volume format',
  },
  'struct.volume.no-entry': {
    class: 'failed',
    message: '{label} has no volume {entry} ({count} in the file)',
    when: '`data.load-volume` with an `entry` past the volumes of the file',
  },
  'struct.volume.color-self': {
    class: 'failed',
    message: '{label} cannot be colored by itself',
    when: '`volume.color-from` naming the volume itself as its source',
  },
  'struct.volume.bad-matrix': {
    class: 'failed',
    message: 'A transform is 16 finite numbers, not {count}',
    when: '`volume.transform` or `particles.transform` with a matrix that is not 16 finite numbers',
  },
  'struct.volume.streamed': {
    class: 'invalid',
    message: '{label} is streamed for {structure}: move the structure',
    when: '`volume.transform` of a volume under a structure (density streamed for it)',
  },
  'struct.volume.no-server': {
    class: 'failed',
    message: 'No density server to stream from',
    when: '`volume.set-streaming` on, with `config.volume.streaming.server` null',
  },
  'struct.volume.no-density': {
    class: 'failed',
    message: '{label} has no density to stream',
    when: '`volume.set-streaming` on a structure with no entry id the server knows',
  },
  'struct.volume.stream-failed': {
    class: 'failed',
    message: "{label}'s density could not be read: {message}",
    when: "`volume.set-streaming` whose server's header failed (Retry: `retry: true`)",
  },
  'struct.particles.no-frames': {
    class: 'failed',
    message: '{label} has no frames',
    when: '`particles.set-frame` or `particles.play` on a list read without frames',
  },
  'struct.particles.no-frame': {
    class: 'failed',
    message: '{label} has no frame {frame}',
    when: '`particles.set-frame` past the frames',
  },
  'struct.particles.no-tiles': {
    class: 'failed',
    message: '{label} is not read by tiles',
    when: '`particles.set-tiles` on a list loaded whole',
  },
  'struct.particles.no-particle': {
    class: 'failed',
    message: '{label} has no particle {particle}',
    when: '`particles.focus` with a particle index past the list',
  },
  'struct.particles.targets-blocked': {
    class: 'blocked',
    message: "{label} is tiled: its targets are its pack's",
    when: '`set-targets` on a tiled list (EC-374)',
  },
} as const satisfies Record<StructCode, CodeEntry>;

/** The command menu, keys and tasks (plugin › Commands › Menu, plugin › Keys, plugin › Reporting › Tasks). */
export const CommandSurfaceCodes = {
  'struct.compose.duplicate-format': {
    class: 'error',
    message: 'The field format "{name}" is given by "{a}" and "{b}"',
    when: "creation, or a lazy part's load: a field format named twice",
  },
  'struct.menu.prefix-taken': {
    class: 'issue',
    message: 'The menu prefix "{char}" of "{owner}" is left out: "{by}" has it',
    when: "a menu model: a prefix's char already taken",
  },
  'struct.menu.prefix-failed': {
    class: 'issue',
    message: 'The menu prefixes of "{owner}" failed: {message}',
    when: "a menu model: a part's `menu.prefixes` threw",
  },
  'struct.keys.missing-command': {
    class: 'issue',
    message: 'Keys skipped, their commands not composed: {keys}',
    when: "a host's or a person's key to a command not composed (EC-390)",
  },
  'struct.keys.invalid': {
    class: 'issue',
    message: 'Keys skipped, not keys: {keys}',
    when: 'a keys table entry that reads as no key',
  },
  'struct.task.aborted': {
    class: 'aborted',
    message: 'The task "{label}" was cancelled',
    when: '`plugin.runTask` aborted: its promise rejects, never logged',
  },
  'struct.task.failed': {
    class: 'issue',
    message: 'The task "{label}" failed: {message}',
    when: "`plugin.runTask`'s work threw: logged, its promise rejects",
  },
} as const satisfies Record<StructCode, CodeEntry>;

/** The tools' areas: shapes, clipping, move, superposition, the state tree (plugin › Tools). */
export const ToolsCodes = {
  'struct.tool.unknown': {
    class: 'invalid',
    message: 'No tool "{tool}"',
    when: '`tool.set` of a tool no part declares',
  },
  'struct.tool.failed': {
    class: 'failed',
    message: '{message}',
    when: "a tool's command failed with no code",
  },
  'struct.move.not-movable': {
    class: 'invalid',
    message: '"{label}" cannot be moved: {reason}',
    when: "a move of a node whose kind's transform command is not composed, a volume streamed for a structure, a shape without its own provider, particles read in tiles, a shape not drawn yet",
  },
  'struct.move.bad-pose': {
    class: 'invalid',
    message: '"{field}" takes {what}',
    when: '`move.set` or `move.nudge` with a position, axis, angle or matrix that is not numbers (a zero axis; a matrix beside a pose)',
  },
  'struct.shape.not-movable': {
    class: 'invalid',
    message: '"{label}" cannot be moved: it has no provider of its own',
    when: '`shape.transform` or `shape.reset-transform` of a shape with no provider (a unit cell)',
  },
  'struct.shape.no-param': {
    class: 'invalid',
    message: '"{label}" has no param "{param}"',
    when: '`shape.update` of a param the representation does not have',
  },
  'struct.clipping.not-found': {
    class: 'invalid',
    message: 'No cut "{ref}"',
    when: 'a `clipping.*` command of a cut that is not there (the cuts listed in the data)',
  },
  'struct.clipping.no-representation': {
    class: 'invalid',
    message: '"{ref}" is not a representation that can be cut',
    when: '`clipping.add` with nothing to cut, or a representation that has no clip',
  },
  'struct.clipping.no-shape': {
    class: 'invalid',
    message: 'No cut shape "{shape}"',
    when: '`clipping.add` or `.update` of a shape that is not plane, sphere, cube, cylinder or infiniteCone',
  },
  'struct.clipping.bad-params': {
    class: 'invalid',
    message: '{message}',
    when: "a cut's vector not three finite numbers (a size not positive, a direction of length 0), an angle out of range",
  },
  'struct.clipping.full': {
    class: 'blocked',
    message: '"{ref}" has 16 cuts already: remove one first',
    when: "`clipping.add` or `.apply` on a representation at the engine's 16 clip objects",
  },
  'struct.clipping.last-representation': {
    class: 'blocked',
    message: 'That is all the cut is on: remove the cut instead',
    when: '`clipping.apply { on: false }` of every representation the cut is on',
  },
  'struct.clipping.cannot-keep': {
    class: 'failed',
    message: 'Only a cut among the first six keeps atoms whole',
    when: "`clipping.keep-whole` of a cut past the engine's six clipping groups",
  },
  'struct.superposition.too-few': {
    class: 'invalid',
    message: 'Superposing needs two or more structures',
    when: 'a `superposition.*` command with fewer than two structures (or structures with atoms to pair)',
  },
  'struct.superposition.unusable': {
    class: 'invalid',
    message: '"{label}" cannot be superposed {how}: {why}',
    when: 'a structure that cannot contribute to the method (no polymer, not one chain, too few atoms, no mapping, unequal counts)',
  },
  'struct.superposition.failed': {
    class: 'failed',
    message: 'The superposition onto "{label}" failed',
    when: "the engine's algorithm found nothing to pair (no convergence, nothing in common, no shared UniProt entry)",
  },
  'struct.state.bad-selector': {
    class: 'invalid',
    message: 'Selector "{selector}": {why} at {at}',
    when: 'a node selector that does not parse (the position and what is expected)',
  },
  'struct.state.not-found': {
    class: 'invalid',
    message: 'No node "{ref}"',
    when: 'a `state.*` command of a ref or selector that names no node',
  },
  'struct.state.ambiguous': {
    class: 'invalid',
    message: '"{selector}" matches {n} nodes: {list}',
    when: 'a one-node `state.*` command whose selector matches several (the data lists them)',
  },
  'struct.state.failed-cell': {
    class: 'failed',
    message: '"{label}" failed ({reason}): retry it with force, or remove it',
    when: '`state.update` of a failed cell, or an update whose values make the cell fail (it keeps its values)',
  },
  'struct.state.no-path': {
    class: 'invalid',
    message: '"{label}" has no param "{path}"',
    when: '`state.update` with a `path` that leads to no param',
  },
  'struct.state.no-transformer': {
    class: 'invalid',
    message: 'No transformer "{id}" for this node',
    when: '`state.apply` of a transformer that is not registered or does not apply to the node (the data lists them)',
  },
  'struct.state.bad-params': {
    class: 'invalid',
    message: '"{field}" is not what it takes',
    when: '`state.apply` or `state.run-action` with params its definition refuses (an unknown key, a wrong type)',
  },
  'struct.state.no-action': {
    class: 'invalid',
    message: '"{action}" does not apply to "{label}"',
    when: '`state.run-action` of an action the node does not offer (the data lists those it does)',
  },
} as const satisfies Record<StructCode, CodeEntry>;

/** The extension host (plugin › Extensions): a lazy part's load, a mount. */
export const ExtensionCodes = {
  'struct.extension.failed': {
    class: 'failed',
    message: '"{id}" could not load: {message}',
    when: 'a lazy part’s load or a mount threw; what it registered is undone, the stub stays, a later use retries (EC-220)',
  },
  'struct.extension.stale': {
    class: 'failed',
    message: 'A newer version is available: reload ("{id}" could not load)',
    when: 'a lazy part’s chunk is gone (a deploy since the page loaded) (EC-220)',
  },
  'struct.extension.stub-mismatch': {
    class: 'failed',
    message: '"{id}" does not match its stub: {problem}',
    when: 'a lazy part loaded with a command, behavior, format, prefix or session kind its stub does not declare (EC-220)',
  },
  'struct.extension.not-applied': {
    class: 'issue',
    message: '"{id}" brings parts applied only at creation, left out: {parts}',
    when: 'a lazy or mounted extension with settings, labels, presets or load actions (a warning)',
  },
  'struct.place.when-threw': {
    class: 'issue',
    message: 'The place entry "{id}" is left out: its `when` failed: {message}',
    when: 'a place entry’s `when` threw: left out, said once (a warning)',
  },
  'struct.extension.unknown': {
    class: 'failed',
    message: 'No extension "{id}"',
    when: '`plugin.extensions.load` of an id nothing composed or mounted',
  },
  'struct.extension.unmounted': {
    class: 'failed',
    message: '"{id}" was removed while it loaded',
    when: 'a lazy part unmounted while its load was in flight: what the load did is undone',
  },
  'struct.extension.in-use': {
    class: 'failed',
    message: '"{id}" is needed by "{by}": remove that first',
    when: 'the removal of a mounted extension another mounted one depends on',
  },
  'struct.extension.duplicate-format': {
    class: 'error',
    message: 'The format "{name}" is read by "{a}" and "{b}"',
    when: 'a mount: a format id another part reads',
  },
} as const satisfies Record<StructCode, CodeEntry>;

/** Every code: the areas' tables (each lane adds its own at its merge). */
export const StructCodeCatalog: Readonly<Record<StructCode, CodeEntry>> = {
  ...ComposeCodes,
  ...EngineCodes,
  ...PluginCodes,
  ...CommandCodes,
  ...HistoryCodes,
  ...SecurityCodes,
  ...PersistenceCodes,
  ...SceneCodes,
  ...SelectionCodes,
  ...SessionCodes,
  ...LookCodes,
  ...BehaviorCodes,
  ...CanvasCodes,
  ...DataCodes,
  ...InteractionCodes,
  ...VolumeCodes,
  ...CommandSurfaceCodes,
  ...ExtensionCodes,
  ...ToolsCodes,
};

/** A catalog message with its names filled (`{id}`). */
export function codeMessage(code: keyof typeof StructCodeCatalog, values: Readonly<Record<string, unknown>> = {}) {
  const entry = StructCodeCatalog[code];
  const template = entry?.message ?? code;
  return template.replace(/\{(\w+)\}/g, (m, k: string) => (k in values ? String(values[k]) : m));
}

/** A code of the catalog: what an outcome that names one is typed by. */
export type StructCatalogCode =
  | keyof typeof ComposeCodes
  | keyof typeof EngineCodes
  | keyof typeof PluginCodes
  | keyof typeof CommandCodes
  | keyof typeof HistoryCodes
  | keyof typeof SecurityCodes
  | keyof typeof PersistenceCodes
  | keyof typeof SceneCodes
  | keyof typeof SelectionCodes
  | keyof typeof SessionCodes
  | keyof typeof LookCodes
  | keyof typeof BehaviorCodes
  | keyof typeof CanvasCodes
  | keyof typeof DataCodes
  | keyof typeof InteractionCodes
  | keyof typeof CommandSurfaceCodes
  | keyof typeof ExtensionCodes;
