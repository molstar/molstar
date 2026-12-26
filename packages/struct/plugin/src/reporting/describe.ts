/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What is on, as text (plugin › Reporting › Describing), a chunk of its own: `plugin.describe()`, and the scene's lines of a
// page's `view.describe()` (viewer › Hosts › A scene in a page).

import { PLUGIN_VERSION } from '@molstar/engine/version';
import { documentOrder, movedBy } from '../load/document-nodes.js';
import {
  type ComponentWords,
  componentInWords,
  type DrawnWords,
  isTransparent,
  labelsInWords,
  levelInWords,
  measurementsInWords,
  primitivesInWords,
  primitivesShape,
  structureNames,
} from '../load/scene-words.js';
import type { SceneNode } from '../models/scene-types.js';
import type { StructPlugin } from '../plugin-types.js';
import type { Scene, ViewIssue } from '../scene-spec.js';
import { quoted } from '@molstar/core/util/line-of-words';
import { nameInWords, oneLine, redactText } from '../security/text.js';
import { whatThereIs } from './can.js';

/** What is said of each kind, of the drawn things and under each structure; the others are counted. */
const EachKind = 12;
/** The longest line of words that are not the scene's own: a problem's, a flavor's. */
const LongLine = 600;

/** `describe()`'s own options, for the plugin, a view and Seq*'s viewer alike. */
export interface DescribeOptions {
  /**
   * What there is, not what is on: `true` everything, a line a command; a name (`'representation'`, `'color themes'`,
   * `'focus.set'`) with what it takes; any other word what has it.
   */
  readonly can?: boolean | string;
}

/** What `describe` was asked for; a text: why it is none of its options. */
export function readAsked(options: DescribeOptions | undefined): { can?: true | string } | string {
  if (options === undefined) return {};
  const line =
    "describe() says what is on, describe({ can: true }) what there is, describe({ can: 'representation' }) that";
  if (typeof options !== 'object' || options === null) return line;
  const other = Object.keys(options).find((k) => k !== 'can');
  if (other !== undefined) return `No option ${nameInWords(other)}: ${line}`;
  const { can } = options;
  if (can === undefined || can === false) return {};
  return can === true || typeof can === 'string' ? { can } : line;
}

/** A problem as a line; `isHint`: something to look at. */
export const problemLine = ({ message, hint, isHint }: Pick<ViewIssue, 'message' | 'hint' | 'isHint'>): string =>
  `${isHint ? 'hint' : 'problem'}: ${oneLine(redactText(`${message}${hint ? `. ${hint}` : ''}`), LongLine)}`;

/** `plugin.describe()`. Whatever it is asked, a text: never a rejection. */
export async function describePlugin(plugin: StructPlugin, options?: DescribeOptions): Promise<string> {
  const asked = readAsked(options);
  if (typeof asked === 'string') return asked;
  if (asked.can !== undefined) return whatThereIs(plugin, asked.can, headOf('this plugin'));
  const isLoading = plugin.models.tasks.busy.value;
  const said = await sceneLines(plugin, isLoading);
  const problems = plugin.issues.value.filter((i) => i.severity !== 'info').slice(-EachKind);
  return [...said, ...problems.map(problemLine)].join('\n');
}

export const headOf = (of: string) => `Mol* ${PLUGIN_VERSION}, what there is in ${of}`;

/** What a plugin's scene has now, a line each; `said`: what the page said of it. */
export async function sceneLines(
  plugin: StructPlugin,
  isLoading: boolean,
  said?: Pick<Scene<never>, 'about' | 'beside'>,
): Promise<string[]> {
  // (what is under a node that failed waits for nothing any more)
  const stateOf = ({ state }: SceneNode) => (state === 'pending' && !isLoading ? 'failed' : state);
  const { scene } = plugin.models;
  // as the scene says them, however it came to be; what others added after
  const order = documentOrder(plugin);
  const placeOf = ({ id }: SceneNode) => order.get(id) ?? Number.MAX_SAFE_INTEGER;
  const inOrder = (nodes: readonly SceneNode[]) => [...nodes].sort((a, b) => placeOf(a) - placeOf(b));
  const lines: string[] = [];
  const names = structureNames(plugin);
  const suffix = (node: SceneNode) =>
    `${node.visible ? '' : node.partly ? ' (some hidden)' : ' (hidden)'}${isTransparent(plugin, node.id) ? ' (fully transparent)' : ''}${node.state === 'ok' ? '' : ` (${stateOf(node)})`}`;
  const roots = inOrder(scene.roots.value);
  const measured = roots.some((n) => n.kind === 'measurement') ? await measurementsInWords(plugin) : undefined;
  const nameOf = (node: SceneNode): ComponentWords | undefined => {
    if (node.kind === 'structure') return { text: names.get(node.id) ?? '' };
    if (node.kind === 'component') return componentInWords(plugin, node.id, node.label, order.has(node.id));
    // (a representation's name is a look's, never a file's)
    if (node.kind === 'representation') return { text: node.label };
    if (node.kind === 'volume-representation') return { text: `${node.label}${levelInWords(plugin, node.id)}` };
    return { text: nameInWords(node.label, 80) };
  };
  const visit = async (node: SceneNode, depth: number, name = nameOf(node)) => {
    const isStructure = node.kind === 'structure';
    const indent = '  '.repeat(depth + 1);
    const about = isStructure ? oneLine(said?.about?.(node.id) ?? '', LongLine) : '';
    const moved = isStructure && movedBy(plugin, node.id) ? '; moved by a person since' : '';
    // (one that is empty has said its own: hidden, or none)
    const state = name?.isEmpty ? '' : suffix(node);
    lines.push(`${'  '.repeat(depth)}${node.kind}: ${name?.text}${about}${moved}${state}`);
    if (name?.isEmpty) return;
    if (isStructure && node.state === 'ok') {
      const hidden = await hiddenIn(plugin, node.id);
      if (hidden.length) lines.push(`${indent}hidden: ${hidden.join(', ')}`);
    }
    const under = new Map<string, number>();
    const isSaid = (kind: string) => {
      const n = (under.get(kind) ?? 0) + 1;
      under.set(kind, n);
      return n <= EachKind;
    };
    for (const child of inOrder(scene.children(node.id).value)) {
      const texts = child.kind === 'representation' ? await labelsInWords(plugin, child.id) : undefined;
      if (texts) for (const text of texts) isSaid('text') && lines.push(`${indent}${text}${suffix(child)}`);
      else {
        const name = nameOf(child);
        if (name !== undefined && isSaid(child.kind)) await visit(child, depth + 1, name);
      }
    }
    const left = countLeft(under);
    if (left) lines.push(`${indent}and ${left}`);
  };
  const kinds = new Map<string, number>();
  const isSaid = (kind: string) => {
    const n = (kinds.get(kind) ?? 0) + 1;
    kinds.set(kind, n);
    return n <= EachKind;
  };
  // a drawn thing by what it is, once: its mesh, its lines and its texts are nodes of their own
  const drawnBy = new Map<string, Shapes>();
  const shapes = new Map<string, NonNullable<ReturnType<typeof primitivesShape>>>();
  for (const node of roots) {
    const shape = node.kind === 'shape' ? primitivesShape(plugin, node.id) : undefined;
    if (!shape) continue;
    shapes.set(node.id, shape);
    const by = drawnBy.get(shape.key);
    if (by) by.set(shape.kind, node);
    else drawnBy.set(shape.key, new Map([[shape.kind, node]]));
  }
  const partly = (drawn: DrawnWords, by: Shapes) => {
    const own = (drawn.shapes ?? []).flatMap((kind) => by.get(kind) ?? []);
    const nodes = own.length ? own : [...by.values()];
    const failed = nodes.find((n) => n.state !== 'ok');
    const isClear = nodes.every((n) => isTransparent(plugin, n.id));
    const isTextSeen = by.get('labels')?.visible;
    return [
      nodes.every((n) => n.visible)
        ? ''
        : nodes.every((n) => !n.visible)
          ? ' (hidden)'
          : isTextSeen
            ? ' (only its text shown)'
            : ' (its text hidden)',
      isClear ? ' (fully transparent)' : '',
      failed ? ` (${stateOf(failed)})` : '',
    ].join('');
  };
  const read = new Map<string, boolean>();
  for (const node of roots) {
    const measurement = measured?.get(node.id);
    const shape = shapes.get(node.id);
    if (measurement) {
      if (isSaid(measurement.kind)) lines.push(`${measurement.text}${suffix(node)}`);
      continue;
    }
    if (shape && !read.has(shape.key)) {
      const drawn = await primitivesInWords(plugin, shape.context);
      read.set(shape.key, !!drawn);
      for (const d of drawn ?? []) if (isSaid(d.kind)) lines.push(`${d.text}${partly(d, drawnBy.get(shape.key)!)}`);
    }
    if ((!shape || !read.get(shape.key)) && isSaid(node.kind)) await visit(node, 0);
  }
  const left = countLeft(kinds);
  if (left) lines.push(`and ${left}`);
  if (!lines.length) lines.push('Nothing is shown');
  const { selection } = plugin.models;
  if (selection && !selection.summary.value.empty)
    lines.push(`selected: ${quoted(oneLine(selection.summary.value.label, LongLine))}`);
  lines.push(...(said?.beside ?? []).map((line) => oneLine(line, LongLine)));
  return lines;
}

/** The shapes of one node of a document's, by what each draws. */
type Shapes = Map<NonNullable<DrawnWords['shapes']>[number], SceneNode>;

/** What was not said: "28 more components", "46 more: 28 texts, 18 distances". */
function countLeft(kinds: ReadonlyMap<string, number>): string | undefined {
  const left = [...kinds].flatMap(([kind, n]) => (n > EachKind ? [[kind, n - EachKind] as const] : []));
  if (!left.length) return undefined;
  const named = (kind: string, n: number) => (n === 1 ? kind : plural(kind));
  if (left.length === 1) return `${left[0][1]} more ${named(...left[0])}`;
  const all = left.reduce((n, [, m]) => n + m, 0);
  return `${all} more: ${left.map(([kind, n]) => `${n} ${named(kind, n)}`).join(', ')}`;
}

/** Of the names a drawn thing is counted as. */
const plural = (kind: string) =>
  kind === 'mesh' || kind === 'box' ? `${kind}es` : kind.startsWith('set ') ? kind.replace('set', 'sets') : `${kind}s`;

/** What of a structure is hidden, whatever draws it: its entities by their names. */
async function hiddenIn(plugin: StructPlugin, structure: string): Promise<readonly string[]> {
  const r = await plugin.commands.run('contents.get', { structure }, { origin: 'host' });
  if (!r.ok || !r.value) return [];
  const hidden = r.value.entities.filter((e) => e.partly || !e.visible);
  const names = hidden.slice(0, EachKind).map((e) => `${e.partly ? 'some of ' : ''}${nameInWords(e.label, 80)}`);
  return hidden.length > EachKind ? [...names, `${hidden.length - EachKind} more`] : names;
}
