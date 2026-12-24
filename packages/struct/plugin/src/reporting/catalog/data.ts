/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The code catalog's rows, a part of it (plugin › Codes): Loading, interaction, volumes and the command surface. Loaded lazily with the first report that needs a text
// (`../codes.ts`).

import type { StructCode } from '../errors.js';
import type { CodeEntry } from '../codes.js';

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
  'struct.data.unreadable': {
    class: 'failed',
    message: 'The data could not be read as {format}',
    when: "a reader of a registered format that could not parse the data it was given (the engine's words are the detail)",
  },
  'struct.data.text-for-binary': {
    class: 'failed',
    message: '{format} is binary: give its bytes, or its base64 text with Base64 on',
    when: 'text that is not base64-flagged given for a format read only from bytes (a pasted map)',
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
  'struct.volume.bad-box': {
    class: 'invalid',
    message: 'A box is two corners of three finite numbers, the first below the second',
    when: "`volume.set-streaming` with a `box` that is not (v5's static box's corners)",
  },
  'struct.volume.box-view': {
    class: 'invalid',
    message: "A box's corners are the box view's, not {view}'s",
    when: '`volume.set-streaming` with a `box` and a `view` other than `box`',
  },
  'struct.volume.not-boxable': {
    class: 'failed',
    message: '{label}: the box cannot be made permanent: {message}',
    when: '`volume.boxify-streaming` on a structure whose density is not streamed around a selection, or with nothing selected yet',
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
