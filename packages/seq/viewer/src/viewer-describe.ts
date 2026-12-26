/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Issue } from '@molstar/core/repr/tree';
import { type ParamType, signature, typeName } from '@molstar/core/repr/schema';
import { type Area, type AreaEntry, allInWords, askedInWords } from '@molstar/core/util/areas-in-words';
import { commandAreas, runLine } from '@molstar/core/util/commands-in-words';
import { inCode, nameInWords, oneLine } from '@molstar/core/util/line-of-words';
import { MOLSTAR_VERSION } from '@molstar/core/version';
import { SeqLanguage } from '@molstar/seq-core/lang';
import type { ResolvedSection } from '@molstar/seq-core/view';
import type { SeqViewer } from './viewer.js';

// `viewer.describe()` (_spec/commands.md "Describing"), a chunk of its own: what is on, a line a section and a track,
// and what is wrong; or what there is, from the language's own description and the viewer's commands.

/** The most said of each kind. */
const Each = 12;
const LongLine = 600;

const problem = ({ message, hint, severity }: Issue) =>
  `${severity === 'info' ? 'hint' : 'problem'}: ${oneLine(`${message}${hint ? `. ${hint}` : ''}`, LongLine)}`;

/** Lines of the first of `all`, and how many are left. */
const some = <T>(all: readonly T[], what: string, say: (it: T) => string | readonly string[], indent = '') => [
  ...all.slice(0, Each).flatMap(say),
  ...(all.length > Each ? [`${indent}and ${all.length - Each} more ${what}`] : []),
];

function windowOf(viewer: SeqViewer, { address, axis, layout, blocks }: ResolvedSection): string {
  const { length } = axis;
  const all = length === undefined ? '' : `, ${length} positions`;
  const shown = viewer.view.get(address);
  if (!shown || viewer.view.isFitted(address)) return `${all}${all ? ', all shown' : ''}`;
  // (a text's window is its lines; of pieces, of blocks and backwards a position is not the axis's)
  if (layout === 'text' || axis.ranges || blocks || axis.dir < 0) return `${all}, a part of them shown`;
  return `, shows ${Math.floor(shown.start) + 1} to ${Math.ceil(shown.end)}${length === undefined ? '' : ` of ${length}`}`;
}

function whatIsOn(viewer: SeqViewer): string {
  const view = viewer.view.resolved.value;
  const { title } = viewer.spec.shown.value.params ?? {};
  const lines: string[] = [];
  if (typeof title === 'string' && title) lines.push(`Shows ${nameInWords(title, 80)}`);
  if (!view?.sections.length) lines.push('Nothing is shown');
  else
    lines.push(
      ...some(view.sections, 'sections', (s) => [
        `section ${oneLine(s.address, 120)}: ${oneLine(s.layout, 40)}${windowOf(viewer, s)}`,
        ...some(
          s.tracks,
          'tracks',
          (t) => {
            const types = [...new Set(t.layers.map((l) => oneLine(String(l.type), 40)))].join(', ');
            const left = t.layers.filter((l) => !l.placed).length;
            const name = t.label || t.address.slice(t.address.lastIndexOf('/') + 1);
            return `  track ${nameInWords(name, 80)}: ${types || 'empty'}${left ? ` (${left} not drawn)` : ''}`;
          },
          '  ',
        ),
      ]),
    );
  const hidden = viewer.hiddenTracks.value;
  if (hidden.length)
    lines.push(
      `hidden: ${hidden
        .slice(0, 3)
        .map((h) => nameInWords(h.label, 80))
        .join(', ')}${hidden.length > 3 ? ` and ${hidden.length - 3} more` : ''}`,
    );
  const selected = viewer.addresses.selectionAddress();
  if (selected) lines.push(`selected: ${oneLine(selected, 200)}`);
  if (!viewer.settled.value) lines.push('Still loading: `await viewer.settle()`, then ask again');
  const said = new Set<string>();
  const issues = [
    ...viewer.modelIssues.value,
    ...viewer.store.issues.value,
    ...viewer.layoutIssues.value,
    ...viewer.behaviorIssues.value,
  ].filter((i) => !said.has(i.code + i.message) && said.add(i.code + i.message));
  return [...lines, ...some(issues, 'problems', problem)].join('\n');
}

function kindEntry(name: string): AreaEntry {
  const {
    doc,
    params = {},
    parents,
  } = SeqLanguage.kinds[name as keyof typeof SeqLanguage.kinds] as {
    doc: string;
    parents: readonly string[];
    params?: Readonly<Record<string, ParamType & { required?: boolean; default?: unknown; doc: string }>>;
  };
  const more = Object.entries(params).map(([key, p]) => {
    const start = p.default === undefined ? '' : `, default ${oneLine(JSON.stringify(p.default), 60)}`;
    return `${key}: ${oneLine(typeName(p), 160)}${p.required ? ', required' : start}. ${oneLine(p.doc, 200)}`;
  });
  return {
    name,
    takes: oneLine(signature(SeqLanguage, name).slice(name.length + 2, -1), 300),
    about: oneLine(doc, 200),
    more: [parents.length ? `Under ${parents.join(', ')}` : 'The root', ...more],
  };
}

/**
 * What the commands take that are given values, by what their ids begin with: the values of a run's context that are data.
 * The others take none, or only what a pointer is over (`PointersOnly`).
 */
const Takes: readonly (readonly [RegExp, string])[] = [
  [/^address\.(?:focus|reveal)$/, "{ address: '/views/main/s', section? }"],
  [/^address\.highlight$/, "{ address: '/views/main/s', channel?, style? }"],
  [/^address\.(?:select|hover)$/, "{ address: '/views/main/s' }"],
  [/^highlight\.clear$/, '{ channel? }'],
  [/^selection\.(?:add|subtract)$/, "{ address: '/views/main/s' }"],
  [/^selection\.bookmark$/, '{ label?, id? }'],
  [/^selection\.copy-letters$/, '{ stored?: boolean }'],
  [/^search\.run$/, "{ pattern: 'GNWK', matcher?, strands?, within? }"],
  [/^search\.go$/, '{ index: 0, focus?: boolean }'],
  [/^search\.(?:next|previous)$/, '{ focus?: boolean }'],
  [/^track\.show$/, "{ address: '/views/main/s/track' } or { all: true }"],
  [/^track\.height$/, "{ address: '/views/main/s/track', height: 'content' | null }"],
  [/^track\.move$/, "{ address: '/views/main/s/track', after: null | a sibling's id }"],
  [/^track\.add$/, "{ address: '/views/main/s', node: a track's node, after? }"],
  [/^track\./, "{ address: '/views/main/s/track' }"],
  [/^layer\.color$/, "{ address: '/views/main/s/track/layer', color: '#ff0000' }"],
  [/^layer\.lanes$/, "{ address: '/views/main/s/track/layer', lanes: 'packed' | 'one' }"],
  [/^layer\.(?:hide|show)$/, "{ address: '/views/main/s/track/layer' }"],
  [/^layer\.channel$/, "{ address: '/views/main/s/track/layer', channel?, value? }"],
  [/^layer\.filter$/, "{ address: '/views/main/s/track/layer', entry: a legend's value }"],
  [/^section\.include$/, "{ address: '/views/main/s', include: names of its sequences | null }"],
  [/^section\.fold$/, "{ address: '/views/main/s', folded?: boolean }"],
  [/^section\.(?:reverse|collapse)$/, "{ address?: '/views/main/s' }"],
  [/^block\.form$/, "{ address: the block's, form: 'whole' | 'residues' | 'atoms' }"],
  [/^block\.reverse$/, "{ address: the block's }"],
  [/^refs\.label$/, "{ address: the ref's, label: text }"],
  [/^refs\.remove$/, "{ address: the ref's }"],
  [/^refs\.add$/, '{ ref: a ref node, within? }'],
  [/^scale\.set$/, "{ address: a scale's, scale: its params }"],
  [/^theme\.value-color$/, "{ address: '/views/main/s/track/layer', entry: a legend's value, color? }"],
  [/^step\.enter$/, '{ step: its id }'],
  [/^groups\.toggle$/, "{ address: the group's }"],
  [/^groups\./, "{ section: '/views/main/s' }"],
  [/^rows\.order$/, "{ track: '/views/main/s/track', order: 'data' | 'tree' | a field }"],
  [/^rows\.(?:pin|hide|show)$/, "{ track: '/views/main/s/track', rows: [0, 1] }"],
  [/^clades\.collapseTo$/, "{ track: '/views/main/s/track', depth: number }"],
  [/^clades\.toggle$/, "{ track: '/views/main/s/track', clade: its name }"],
  [/^clades\./, "{ track: '/views/main/s/track' }"],
  [/^theme\.cvd-safe$/, '{ on?: boolean }'],
  [/^(?:view\.(?!back|forward)|block\.)/, "{ section: '/views/main/s' }"],
];
/** Run by a pointer or a key over the picture: what they act on is no data. */
const PointersOnly =
  /^(?:selection\.(?:set|extend|toggle)|window\.|navigator\.|cursor\.|legend\.|preview\.|address\.unhover)/;

/** The commands with what each is given: `viewer.execute(id, given)`. */
const commandsOf = (viewer: SeqViewer): Area[] => {
  const run = 'viewer.execute';
  const told = viewer.commands.filter(({ id }) => !PointersOnly.test(id));
  const areas = commandAreas(
    told.map(({ id, title, description }) => ({ id, title, description: description ?? '', arguments: [] })),
  );
  return areas.map((a) => ({
    ...a,
    entries: a.entries.map((e): AreaEntry => {
      const takes = Takes.find(([is]) => is.test(e.name))?.[1];
      const given = takes === undefined ? ([{}, '{}'] as const) : givenNow(viewer, takes);
      const not = given && notNow(viewer, e.name, given[0]);
      return {
        ...e,
        ...(takes ? { takes } : {}),
        more: !given ? [] : [not === undefined ? `Run: ${runLine(run, e.name, given[1])}` : `Not now: ${not}`],
      };
    }),
  }));
};

/**
 * What a command takes, whole, as data and as code: the addresses of the first section, track and layer there are, what
 * may be left out left out. None: a value in it is only described, or nothing there has such an address.
 */
function givenNow(viewer: SeqViewer, takes: string): readonly [object, string] | undefined {
  const sections = viewer.view.resolved.value?.sections ?? [];
  const section = sections.find((s) => s.tracks.some((t) => t.layers.length)) ?? sections[0];
  const track = section?.tracks.find((t) => t.layers.length) ?? section?.tracks[0];
  const there: Record<string, string | undefined> = {
    '/views/main/s/track/layer': track?.layers[0]?.address,
    '/views/main/s/track': track?.address,
    '/views/main/s': section?.address,
  };
  const text = takes
    .replace(/ or \{.*$/, '')
    .replace(/(?:, |(?<=\{ ))\w+\?(?:: [^,}]+)?/g, '')
    .replace(/\{\s*\}/, '{}')
    .replace(/ \| [^,}]+(?= \})/g, '');
  // (`its id`, `a field`: words, no values)
  if (!/^\{(?: \w+: (?:'[^']*'|\[[^\]]*\]|\d+|true|false|null)(?:,(?= )| (?=\})))*\}$/.test(text)) return undefined;
  const values = [...text.matchAll(/'([^']*)'/g)].map(([, v]) => (Object.hasOwn(there, v) ? there[v] : v));
  if (values.includes(undefined)) return undefined;
  const fill = (code: string, by: (text: string) => string) => {
    let n = 0;
    return code.replace(/'[^']*'/g, () => by(values[n++]!));
  };
  return [JSON.parse(fill(text.replace(/(\w+): /g, '"$1": '), JSON.stringify)), fill(text, inCode)];
}

/** Why a command does not run on `given` now. */
function notNow(viewer: SeqViewer, id: string, given: object): string | undefined {
  const can = viewer.commands.find((c) => c.id === id)?.when?.(given);
  if (can === undefined || can === true) return undefined;
  return typeof can === 'string' ? oneLine(can, 200) : 'not available';
}

/** What `mountSequence` gave: a view of its own few calls, no viewer. */
const Mounted: Area = {
  name: 'view',
  about: "what mountSequence returned, or the element's own, element.molstar.app",
  entries: [
    {
      name: 'update',
      takes: '(what)',
      about: "shows letters, 'MPNFSGNWK', a SeqViewSpec, or another structure's view",
    },
    { name: 'ready', about: 'a promise of { ok, issues }, once it is shown' },
    { name: 'describe', takes: '({ can }?)', about: 'what is on, or what there is' },
    { name: 'dispose', takes: '()', about: 'takes it out of the page' },
  ],
};

const areasOf = (viewer: SeqViewer, isMounted: boolean): Area[] => [
  ...(isMounted ? [Mounted] : []),
  {
    name: 'SeqViewSpec kinds',
    about: 'what a view is written with: createSeqSpec() of @molstar/seq-core/lang, or { kind, id, params, children }',
    entries: Object.keys(SeqLanguage.kinds).map(kindEntry),
  },
  ...(isMounted ? [] : commandsOf(viewer)),
];

/** `isMounted`: asked by `mountSequence`'s view, whose page has no viewer to run a command of. */
export function describeSeq(
  viewer: SeqViewer,
  options: { readonly can?: boolean | string } = {},
  isMounted = false,
): string {
  const line = "describe() says what is on, describe({ can: true }) what there is, describe({ can: 'track' }) that";
  const other = typeof options === 'object' && options ? Object.keys(options).find((k) => k !== 'can') : '';
  if (other !== undefined) return other ? `No option ${nameInWords(other)}: ${line}` : line;
  const { can } = options;
  if (can === undefined || can === false) return whatIsOn(viewer);
  const areas = areasOf(viewer, isMounted);
  if (typeof can === 'string') return askedInWords(can, areas);
  if (can !== true) return line;
  const run = isMounted
    ? `Changed by: await view.update(spec)`
    : `A command: ${runLine('viewer.execute', 'id', 'given')} answers its message, or why it does not run`;
  const head = `Mol* ${MOLSTAR_VERSION}, what there is in this sequence ${isMounted ? 'view' : 'viewer'}`;
  return allInWords(`${head}\nOne of them: describe({ can: 'track' }). ${run}`, areas);
}
