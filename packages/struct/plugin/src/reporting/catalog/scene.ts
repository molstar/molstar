/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The code catalog's rows, a part of it (plugin › Codes): The scene, the look and the session. Loaded lazily with the first report that needs a text
// (`../codes.ts`).

import type { StructCode } from '../errors.js';
import type { CodeEntry } from '../codes.js';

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
    when: '`structure.show-unit-cell` of a model without a cell; `structure.update-unit-cell` of a node that is no unit cell',
  },
  'struct.representation.unknown-type': {
    class: 'invalid',
    message: 'No representation type "{type}"',
    when: '`representation.set` of a type not composed',
  },
  'struct.representation.no-path': {
    class: 'invalid',
    message: 'No param "{path}"',
    when: '`representation.update` (and `structure.update-unit-cell`) of a path its params lack',
  },
  'struct.representation.bad-value': {
    class: 'invalid',
    message: '"{path}" cannot be that value',
    when: '`representation.update` (and the volume, particle and unit cell updates) of a value its param refuses: a choice it has not, a number out of range, a wrong type',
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
    when: "a custom property that failed to compute or fetch (EC-262), a cell that failed in a command's commit",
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
  'struct.effects.no-representation': {
    class: 'failed',
    message: 'Nothing shown there to apply it to',
    when: '`structure.explode`, `unwind` or `theme-strength` on structures with no representation',
  },
  'struct.effects.bad-color': {
    class: 'invalid',
    message: '"{color}" is no color',
    when: '`structure.bounding-box` with a color that reads as none',
  },
  'struct.animation.effect-set': {
    class: 'failed',
    message: '{message}',
    when: '`animation.play` of unwind or explode while the same effect is set (`structure.unwind`, `structure.explode`)',
  },
  'struct.animation.cannot': {
    class: 'failed',
    message: '{reason}',
    when: '`animation.play` of an animation the engine says cannot play now (the interpolation with fewer than two snapshots)',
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
  'struct.snapshot.no-transition': {
    class: 'failed',
    message: '"{key}" has no transition',
    when: '`snapshot.edit-transition` of a step without a transition (`snapshot.add-frame` makes one)',
  },
  'struct.snapshot.bad-frames': {
    class: 'invalid',
    message: '{message}',
    when: '`snapshot.edit-transition` with a list of lengths that is not one per frame, or a frame that is not there',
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
