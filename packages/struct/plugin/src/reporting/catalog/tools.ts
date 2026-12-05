/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The code catalog's rows, a part of it (plugin › Codes): The tools and the extension host. Loaded lazily with the first report that needs a text
// (`../codes.ts`).

import type { StructCode } from '../errors.js';
import type { CodeEntry } from '../codes.js';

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
