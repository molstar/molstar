/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The code catalog's rows, a part of it (plugin › Codes): Selection, behaviors and the canvas. Loaded lazily with the first report that needs a text
// (`../codes.ts`).

import type { StructCode } from '../errors.js';
import type { CodeEntry } from '../codes.js';

/** Targets, the selection, focus and measurements (plugin › Targets, plugin › Selection, plugin › Focus). */
export const SelectionCodes = {
  'struct.target.invalid-query': {
    class: 'invalid',
    message: '{language} query at {offset}: {error}',
    when: 'query text that does not compile, explained with its position and never run (EC-5)',
  },
  'struct.target.invalid-place': {
    class: 'invalid',
    message: 'Not a place: {problem}',
    when: "a place as data (a command's target, `plugin.targets.place`) with a name there is none of, of two kinds of names, or of a structure not there",
  },
  'struct.target.undefined': {
    class: 'invalid',
    message:
      "No target: '{field}' is undefined (a click on nothing gives none); leave it out for the command's default",
    when: 'a run given a target that is `undefined`: refused, never taken for the default (the selection, everything)',
  },
  'struct.target.no-language': {
    class: 'invalid',
    message: "This plugin reads no {language}: '{text}'. Write an address, 'A:45-60'.",
    when: 'text of the configured language (`config.targets.defaultLanguage`) where no composed feature brings it',
  },
  'struct.target.nothing': {
    class: 'issue',
    message: "'{target}' is nothing in {structures}{chains}. The {layer} is kept, and shows once something matches.",
    when: 'a style layer whose target matches nothing now, a warning: the layer stays (EC-313)',
  },
  'struct.target.part-nothing': {
    class: 'issue',
    message: '{title}; {parts}',
    when: "a part of a target's address list that selects nothing where others do, in a run no person made; a person's answer says it",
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
  'struct.selection.query-key-taken': {
    class: 'issue',
    message: 'The keyword "{name}" makes the query key "{key}" another has: it is left out of the menu',
    when: 'two keywords whose names make one generated query key (`selection.set.keyword.<key>`), said once each',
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
  'struct.canvas.part-failed': {
    class: 'failed',
    message: '{part} could not be loaded: {message}',
    when: 'a lazy canvas part whose code does not load, for the view (its setting says so) or for an image that needs it; setting it again, or the next image, fetches it again',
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
  'struct.export.no-hdr': {
    class: 'issue',
    message: 'Saved as a standard JPEG: {reason}',
    when: '`export.image`: JPEG HDR',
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
