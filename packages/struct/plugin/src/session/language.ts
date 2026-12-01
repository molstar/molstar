/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The session language (plugin › Session): one `molstar-session` language, assembled when the plugin is created from
// the transformers the composition lists (each a kind of the `data` level, its params the transformer's) and the kinds
// features own. The levels and the cell namespace are the language's own version; a transformer's params are
// versioned by the part that owns it. Built in code and checked by repr's `defineLanguage` (no repr change needed).
//
// What repr cannot say, the plugin checks itself (`checkSession`): ids unique across the `data` level (repr's are
// unique among siblings), and the `cell:` namespace's values (a param name with a `:` is not one repr declares; a key
// in a foreign namespace is carried unchecked).

import { IdPattern, type Issue, KindPattern, type Node, visitTree } from '@molstar/core/repr/tree';
import { defineLanguage, type Fields, type KindSpec, type Language, validate } from '@molstar/core/repr/schema';
import type { StateTransformer } from '@molstar/core/state';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { SessionKind } from './types.js';
import { paramKey } from './values.js';

export const SessionLanguageId = 'molstar-session';
/** The levels' and the cell namespace's version (semver): a newer major is refused. */
export const SessionVersion = '1.0.0';

/** The engine's own transformer namespace: its kinds are written bare. */
const EngineNamespace = 'ms-plugin';

/** The language's own kinds: no transformer may be written as one. */
const LevelKinds = [
  'session',
  'data',
  'scene',
  'look',
  'behaviors',
  'behavior',
  'sequences',
  'sequence-bands',
  'band',
  'selections',
  'camera-views',
  'saved-view',
  'view',
  'camera',
  'snapshots',
  'step',
  'assets',
  'asset',
] as const;

/** A transformer's kind: `ms-plugin.x` is `x`, `ns.x` is `ns:x`; undefined when its id is no kind. */
export function kindOfTransformer(id: string): string | undefined {
  const dot = id.indexOf('.');
  if (dot < 0) return undefined;
  const ns = id.slice(0, dot);
  const name = id.slice(dot + 1);
  const kind = ns === EngineNamespace ? name : `${ns}:${name}`;
  if (!KindPattern.test(kind) || (LevelKinds as readonly string[]).includes(kind)) return undefined;
  return kind;
}

/** A transformer id from its kind (the inverse of `kindOfTransformer`). */
export function transformerOfKind(kind: string): string {
  const colon = kind.indexOf(':');
  return colon < 0 ? `${EngineNamespace}.${kind}` : `${kind.slice(0, colon)}.${kind.slice(colon + 1)}`;
}

/** The cell namespace: the engine cell's own state, typed here (repr carries a namespaced key unchecked). */
export const CellKeys = {
  'cell:hidden': 'boolean',
  'cell:collapsed': 'boolean',
  'cell:locked': 'boolean',
  'cell:ghost': 'boolean',
  'cell:hidden-parts': 'strings',
  'cell:tags': 'strings',
  'cell:depends-on': 'strings',
} as const;

export interface SessionLanguage {
  readonly language: Language;
  /** Kind → transformer, for the kinds of the `data` level. */
  readonly transformers: ReadonlyMap<string, StateTransformer>;
  /** Kinds whose params could not be listed (a definition that needs its input): unknown params not reported. */
  readonly openKinds: ReadonlySet<string>;
}

const any = (doc: string) => ({ type: 'any', doc }) as const;
const str = (doc: string) => ({ type: 'string', doc }) as const;

/**
 * The language of one composition: its levels, a kind per listed transformer (two listing one transformer is one
 * kind), and the features' own kinds. `context` is what a definition's params read (the engine).
 */
export function buildSessionLanguage(
  transformers: readonly StateTransformer[],
  kinds: readonly SessionKind[] = [],
  context?: unknown,
): SessionLanguage {
  const byKind = new Map<string, StateTransformer>();
  const openKinds = new Set<string>();
  const cellKinds: Record<string, KindSpec> = {};
  for (const t of transformers) {
    const kind = kindOfTransformer(t.id);
    if (!kind || byKind.has(kind)) continue;
    byKind.set(kind, t);
  }
  for (const k of kinds) if (KindPattern.test(k.kind) && !byKind.has(k.kind)) openKinds.add(k.kind);
  const cellParents = ['data', ...byKind.keys(), ...openKinds];
  for (const [kind, t] of byKind) {
    let params: Fields | undefined;
    try {
      const def = t.definition.params;
      const pd: PD.Params =
        typeof def === 'function' ? (def as (a: unknown, c: unknown) => PD.Params)(undefined, context) : (def ?? {});
      const fields: Record<string, { type: 'any'; doc: string }> = {};
      for (const name of Object.keys(pd)) {
        const key = paramKey(name);
        if (IdPattern.test(key)) fields[key] = any(pd[name].label ?? name);
      }
      params = fields;
    } catch {
      openKinds.add(kind);
    }
    cellKinds[kind] = {
      doc: t.definition.display?.name ?? kind,
      parents: cellParents,
      ids: 'required',
      ...(params ? { params } : {}),
    };
  }
  for (const k of kinds) {
    if (cellKinds[k.kind] || !KindPattern.test(k.kind)) continue;
    cellKinds[k.kind] = { doc: k.kind, parents: cellParents, ids: 'required' };
  }
  const level = (doc: string, parents: string[], params?: Fields, ids?: KindSpec['ids']): KindSpec => ({
    doc,
    parents,
    ...(params ? { params } : {}),
    ...(ids ? { ids } : {}),
  });
  const language = defineLanguage({
    id: SessionLanguageId,
    version: SessionVersion,
    doc: 'A Struct* session: the scene, its look, the settings, the views, the story and the assets.',
    root: 'session',
    kinds: {
      session: level('The session', [], {
        version: { ...str('The language version'), required: true },
        title: str('A title'),
        description: str('A description'),
        requires: any('Extensions and their versions'),
        thumbnail: str("A picture of it: a PNG data URL (v5's image)"),
        'duration-ms': { type: 'number', doc: "How long it shows as a step of a story (v5's durationInMs)" },
      }),
      data: level("The scene: the engine's cells", ['session', 'step'], undefined, 'forbidden'),
      scene: level("The scene's options: component options, interactivity", ['session', 'step'], {
        components: any('Component options'),
        interactivity: any('Interactivity'),
      }),
      look: level('The look of one view', ['scene'], { props: any("The canvas's look") }, 'required'),
      behaviors: level("Settings of the composition's behaviors that differ from defaults", ['session']),
      behavior: level("A behavior's settings", ['behaviors'], { params: any('Its params') }, 'required'),
      sequences: level('The sequence view', ['session'], { spec: any('A SeqViewSpec') }),
      selections: level('Named selections', ['session'], { items: any('Named selections as queries') }),
      'camera-views': level('Named views: cameras kept under a name (the document: a save is a step)', ['session']),
      'saved-view': level('A named view', ['camera-views'], { camera: any('The camera') }, 'required'),
      'sequence-bands': level('How the sequence band shows each structure: chains, tracks, colors', ['session']),
      band: level(
        "A structure's band (its id the structure's)",
        ['sequence-bands'],
        { band: any('The band') },
        'required',
      ),
      view: level('Cameras by view and the current step', ['session'], { current: str('The current step key') }),
      camera: level(
        'A camera',
        ['view', 'step'],
        { snapshot: any('The camera'), transition: any('How it moves') },
        'required',
      ),
      snapshots: level('The story', ['session'], {
        'delay-ms': { type: 'number', doc: 'A step without a duration' },
        'play-on-load': { type: 'boolean', doc: "The story plays when the session is opened (v5's play on load)" },
      }),
      step: level(
        'A step of the story',
        ['snapshots'],
        {
          title: str('Its title'),
          description: str('Markdown'),
          'description-format': { type: 'string', enum: ['markdown', 'plaintext'], doc: 'How the description reads' },
          'duration-ms': { type: 'number', doc: 'How long it shows when playing' },
          include: { type: 'list', of: { type: 'string' }, doc: 'The levels it includes' } as never,
          form: { type: 'string', enum: ['patch', 'full'], doc: 'A patch over the base or a full state' },
          patch: any("A patch over the session's data level"),
          image: str('An asset id'),
          transition: any('Frames'),
          engine: any('The rest of the step as the engine keeps it'),
        },
        'required',
      ),
      assets: level('The asset index', ['session']),
      asset: level(
        'An asset',
        ['assets'],
        {
          source: { type: 'string', enum: ['url', 'file'], doc: 'Read again on open, or held', required: true },
          url: str('A URL asset'),
          name: str('A file name'),
          size: { type: 'integer', doc: 'Bytes' },
          hash: str('Its bytes, hashed'),
          encoding: { type: 'string', enum: ['text', 'binary', 'json'], doc: 'How raw data reads it' },
          held: { type: 'boolean', doc: 'Its bytes in the archive' },
          copy: str('The asset holding the same bytes'),
          title: str('A title'),
          body: str("A request's body"),
          headers: any("A request's headers"),
        },
        'required',
      ),
      ...cellKinds,
    },
  } as const satisfies Language as Language);
  return { language, transformers: byKind, openKinds };
}

const issue = (code: string, message: string, address?: string): Issue =>
  ({ code, severity: 'error', message, ...(address ? { address } : {}) }) as Issue;

/**
 * Every issue of a session tree: repr's validation against the language (unknown params of open kinds left out), the
 * cell namespace's values, and ids unique across each `data` level.
 */
export function checkSession(lang: SessionLanguage, root: Node, maxIssues = 100): Issue[] {
  const issues = validate(lang.language, root, { maxIssues }).filter(
    (i) => !(i.code === 'repr.schema.param.unknown' && openKindAt(lang, root, i.path)),
  );
  for (const data of dataLevels(root)) {
    const seen = new Set<string>();
    visitTree(data, (n) => {
      if (n === data) return;
      if (n.id !== undefined) {
        if (seen.has(n.id)) issues.push(issue('repr.schema.id.duplicate', 'An id twice in the data level', n.id));
        seen.add(n.id);
      }
      for (const [k, type] of Object.entries(CellKeys)) {
        const v = n.params?.[k];
        if (v === undefined) continue;
        const ok =
          type === 'boolean' ? typeof v === 'boolean' : Array.isArray(v) && v.every((x) => typeof x === 'string');
        if (!ok)
          issues.push(
            issue(
              'repr.schema.param.type',
              `${k} is not ${type === 'boolean' ? 'true or false' : 'a list of words'}`,
              n.id,
            ),
          );
      }
    });
  }
  return issues;
}

/** The `data` levels of a session: its own and its full steps'. */
export function dataLevels(root: Node): Node[] {
  const out: Node[] = [];
  for (const c of root.children ?? []) {
    if (c.kind === 'data') out.push(c);
    if (c.kind === 'snapshots')
      for (const s of c.children ?? []) for (const d of s.children ?? []) if (d.kind === 'data') out.push(d);
  }
  return out;
}

function openKindAt(lang: SessionLanguage, root: Node, path: readonly (string | number)[] | undefined): boolean {
  if (!path) return false;
  let n: Node | undefined = root;
  for (let i = 0; i + 1 < path.length && n; i += 2) {
    if (path[i] !== 'children') break;
    n = n.children?.[path[i + 1] as number];
  }
  return !!n && lang.openKinds.has(n.kind);
}
