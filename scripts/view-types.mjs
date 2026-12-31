/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The types of `molstar`'s own files, beside them (`build/view/*.d.ts`; distributions/molstar/_spec/README.md, Types):
// small enough to be read whole at one address, and what a page with no npm is checked against.

import fsSync from 'node:fs';
import path from 'node:path';
import { pathToFileURL } from 'node:url';
import { resolveExport } from './workspace/exports.mjs';
import { rollTypes } from './workspace/types-rollup.mjs';

const Plugin = '@molstar/struct-plugin/plugin-types#StructPlugin';
const Feature = '@molstar/struct-plugin/spec#StructFeature';
const Features = '@molstar/struct-plugin/default';
const Panels = '@molstar/struct-viewer/ui';

const NodeStop = {
  '@molstar/core/repr/tree/node#Node': {
    why: 'columns of typed arrays, remarks and the rest a tree may hold, which a spec written by hand has none of',
    as: `
/** A node of a SeqViewSpec, as JSON; the root's \`kind\` is \`spec\`. */
interface SpecNode {
  readonly kind: string;
  /** Unique among its siblings. */
  readonly id?: string;
  readonly params?: Readonly<Record<string, unknown>>;
  readonly children?: readonly SpecNode[];
}`,
  },
};
const NodeName = { '@molstar/core/repr/tree/node#Node': 'SpecNode' };

/**
 * Where the types end, and what is said there: past these is the engine (1.8 MB of types). Each is checked against the
 * real one (`agreement`). Methods, not properties: they take the plugin, whose real type asks for more.
 */
const stops = (features) => ({
  ...NodeStop,
  [Plugin]: {
    why: 'the engine: every model, command and feature',
    as: `
/**
 * Mol* itself, as much of it as a page asks for most. All of it is typed in the npm package \`@molstar/struct-plugin\`.
 */
interface StructPlugin {
  readonly commands: Commands;
  /**
   * One value of the scene, followed, for a control of the page's own: \`value('density', 'isovalue')\`,
   * \`value('ligand', 'color')\`: what has it, by its name in the scene, and what of it.
   */
  value(of: string, what: string): SceneValue;
  /** What happens: \`issue\` (a problem, said), \`key\`, \`click\`, \`hover\`. Returns its removal. */
  on(kind: 'issue' | 'key' | 'click' | 'hover', then: (e: any) => void): () => void;
  /** Waits until nothing is loading, computed or drawn. */
  settle(options?: { timeoutMs?: number; signal?: AbortSignal }): Promise<{ readonly settled: boolean }>;
  dispose(): Promise<void>;
}`,
    uses: {
      Commands: '@molstar/struct-plugin/commands/table#StructGroupScope',
      SceneValue: '@molstar/struct-plugin/values/types#StructValue',
    },
  },
  '@molstar/struct-plugin/commands/table#StructGroupScope': {
    why: 'its `run` is typed by the table of every command',
    as: `
interface Commands {
  /**
   * Runs a command by its id: \`run('camera.reset')\`. Never rejects. \`value\`: what the command gives; of one that makes
   * something, \`value.ref\`. Not ok: why, and what is taken; for an unknown id the nearest one, or what brings it.
   */
  run(
    id: string,
    args?: object,
    options?: { signal?: AbortSignal },
  ): Promise<{
    readonly ok: boolean;
    readonly value?: any;
    readonly message?: string;
    readonly hint?: string;
    readonly allowed?: readonly string[];
  }>;
}`,
  },
  '@molstar/struct-plugin/values/types#StructValue': {
    why: 'typed by the table of every value',
    as: `
interface SceneValue {
  /** Now; undefined: nothing has it, or it is no one value (\`message\`). */
  readonly value: { readonly value: any; subscribe(then: (value: any) => void): unknown };
  /** What a number may be: a slider's ends. */
  readonly limits: { readonly value: { readonly min: number; readonly max: number; readonly step: number } };
  /** Why there is none, or why the last change failed. */
  readonly message: { readonly value: string | undefined };
  /** One change, one step of undo; never rejects. */
  set(value: any): Promise<{ readonly ok: boolean; readonly message?: string }>;
  /** While a control moves (\`input\`); \`commit\` (\`change\`) makes one step of it all. */
  onChange(value: any): void;
  commit(): Promise<{ readonly ok: boolean; readonly message?: string }>;
}`,
  },
  '@molstar/struct-plugin/selection/added-words#WordRunContext': {
    why: 'it has the models and the reader of targets',
    as: `
/** What a command written as a function may use: the run it stands in, with that run's rights and its one step. */
interface WordRunContext {
  readonly commands: Commands;
  /** Fires when the run is stopped. */
  readonly signal: AbortSignal;
}`,
    uses: { Commands: '@molstar/struct-plugin/commands/table#StructGroupScope' },
  },
  '@molstar/struct-plugin/scene-spec#SceneSpec': {
    why: 'its `open` is given the engine: who writes a kind of scene does it with npm',
    as: `
/** A kind of scene \`createMount\` takes: \`Parts\`, \`MolViewSpec\`. */
interface SceneSpec<T> {
  readonly id: string;
  /** The line to write, for one who passed something else. */
  readonly example: string;
  is(value: unknown): value is T;
}`,
  },
  [Feature]: {
    why: 'it is given the engine: who writes one does it with npm',
    as: `
/** A feature of the plugin, for \`createMount\`: \`Sequence\`, and those of \`features()\`. */
interface StructFeature {
  readonly id: string;
  readonly title: string;
}`,
  },
  '@molstar/struct-plugin/features/sequence/part#SequencePart': {
    why: "a Seq* extension has all of its drawing: who writes one, or names Seq*'s own, does it with npm",
    as: `
/** A part of the sequence, for \`Sequence.with({ parts })\`: \`RingsPart\`, or another package's. */
interface SequencePart {
  readonly id: string;
}`,
  },
  '@molstar/struct-plugin/spec#StructPluginSpec': {
    why: 'its extensions are given the engine',
    as: `
interface StructPluginSpec {
  /** \`const { Tools, Measurement } = await features()\`. */
  readonly features: readonly StructFeature[];
  readonly extensions?: readonly { readonly id: string }[];
  /** By area and key; a wrong one is said in the console, with the nearest. */
  readonly config?: { readonly [area: string]: any };
}`,
    uses: { StructFeature: Feature },
  },
  '@molstar/engine-headless/canvas-host#CanvasHost': {
    why: "a test's own canvas",
    as: '/** What draws, made for an element (`createMount` for a test; a page needs none). */\ntype CanvasHost = any;',
  },
  'io-ts': {
    why: 'a package of its own, which says what a MolViewSpec value is',
    namespace: 'iots',
    as: `
/** What the schemas below are said in: of each only the type of its values, \`_A\`. */
declare namespace iots {
  interface Type<A, O = A, I = unknown> { readonly _A: A }
  type Any = Type<any, any, any>;
  type TypeOf<T extends Any> = T['_A'];
  type StringC = Type<string>;
  type NumberC = Type<number>;
  type BooleanC = Type<boolean>;
  type RefinementC<T extends Any, A> = Type<A>;
  type ArrayC<T extends Any> = Type<TypeOf<T>[]>;
  type RecordC<K extends Any, V extends Any> = Type<{ [k: string]: TypeOf<V> }>;
  type TupleC<T extends Any[]> = Type<{ [K in keyof T]: TypeOf<T[K]> }>;
  type UnionC<T extends Any[]> = Type<TypeOf<T[number]>>;
  type IntersectionC<T extends [Any, Any]> = Type<TypeOf<T[0]> & TypeOf<T[1]>>;
  type TypeC<P extends Record<string, Any>> = Type<{ [K in keyof P]: TypeOf<P[K]> }>;
  type PartialC<P extends Record<string, Any>> = Type<{ [K in keyof P]?: TypeOf<P[K]> }>;
}`,
  },
  [Features]: {
    why: 'every feature, each given the engine',
    as: `{
  /** All of them, as the whole viewer has: \`createMount([Parts], { features: DefaultStructPluginSpec().features })\`. */
  DefaultStructPluginSpec(): StructPluginSpec;
} & { readonly [name in ${features.map((f) => `'${f}'`).join(' | ')}]: StructFeature }`,
    uses: { StructFeature: Feature, StructPluginSpec: '@molstar/struct-plugin/spec#StructPluginSpec' },
  },
  [Panels]: {
    why: "the viewer's panels, whose spec has all of them",
    as: `{
  /** The viewer's own panels and controls over a view's plugin: \`createStructUi((await view.plugin)!)\`. */
  createStructUi(plugin: StructPlugin, given?: { readonly theme?: 'light' | 'dark'; readonly keys?: boolean }): {
    /** A panel in an element, or its id. */
    mount(
      id: 'core.tab.scene' | 'core.scene.inspector' | 'core.tab.export' | 'core.tab.selection' | 'core.selection.mode'
        | 'core.selection.field' | 'core.frame.selection-bar' | 'core.frame.status',
      target: HTMLElement | string,
    ): { dispose(): void };
    /** One control for one value: \`control(plugin.value('density', 'isovalue'), 'level')\`. */
    control(
      value: SceneValue,
      target: HTMLElement | string,
      options?: { readonly label?: string; readonly compact?: boolean },
    ): { dispose(): void };
    dispose(): void;
  };
}`,
    uses: { StructPlugin: Plugin, SceneValue: '@molstar/struct-plugin/values/types#StructValue' },
  },
});

const renames = {
  // (MolViewSpec's own `Node` keeps its name)
  ...NodeName,
  '@molstar/struct-plugin/commands/table#StructGroupScope': 'Commands',
  '@molstar/struct-plugin/values/types#StructValue': 'SceneValue',
};

const Start = ['mount', 'structure', 'show', 'color', 'label', 'focus', 'mountSequence', 'View', 'MountOptions'];

const headOf = (version, file, what) => `
// Mol* ${version}, the types of ${file}${what}
// How to use it, and to check a page against this: https://cdn.jsdelivr.net/npm/molstar@${version}/README.md`;

const outputsOf = (version) => [
  {
    file: 'molstar-view.d.ts',
    entry: 'start',
    first: Start,
    head: `${headOf(version, 'molstar-view.js', ', and of the global `molstar` of molstar-view.global.js (without `panels`).')}
export as namespace molstar;`,
  },
  {
    file: 'molstar-mvs.d.ts',
    owns: (id) => id === 'io-ts' || id.startsWith('@molstar/mvs-builder/'),
    about:
      'MolViewSpec: its document and builder. Read it to write a scene with createMVSBuilder(), not for the parts here.',
    head: headOf(version, 'MolViewSpec', ' in it: the document and its builder (`createMVSBuilder`).'),
  },
  {
    file: 'molstar-molql.d.ts',
    owns: (id) => id.startsWith('@molstar/struct-query-language/') && !id.endsWith('#Expression'),
    about: "Mol*'s query language. Read it for a place no text says, written with MolScriptBuilder.",
    head: headOf(version, "Mol*'s query language", ' in it (`MolScriptBuilder`).'),
  },
];

/** The packages' built types, by package name: `{ read, resolve, keyOf }` for the roll-up. */
function workspace(root) {
  const { packages } = JSON.parse(fsSync.readFileSync(path.join(root, 'scripts/workspace/inventory.json'), 'utf8'));
  const dirs = new Map(packages.map((p) => [p.name, path.join(root, p.path)]));
  const manifests = new Map();
  const exportsOf = (name) => {
    if (!manifests.has(name))
      manifests.set(name, JSON.parse(fsSync.readFileSync(path.join(dirs.get(name), 'package.json'), 'utf8')).exports);
    return manifests.get(name);
  };
  return {
    read: (file) => (fsSync.existsSync(file) ? fsSync.readFileSync(file, 'utf8') : undefined),
    resolve(from, name) {
      if (name.startsWith('.')) return path.resolve(path.dirname(from), name.replace(/\.js$/, '.d.ts'));
      if (name === 'io-ts') return name;
      const [scope, pkg, ...rest] = name.split('/');
      const dir = dirs.get(`${scope}/${pkg}`);
      const types =
        dir && resolveExport(exportsOf(`${scope}/${pkg}`), rest.length ? `./${rest.join('/')}` : '.')?.types;
      return types && path.join(dir, types);
    },
    keyOf(file) {
      for (const [name, dir] of dirs)
        if (file.startsWith(`${dir}/lib/`))
          return `${name}/${file.slice(dir.length + 5).replace(/(?:\/index)?\.d\.ts$/, '')}`;
      return file;
    },
    fileOf(key) {
      const [scope, pkg, ...rest] = key.split('/');
      const file = path.join(dirs.get(`${scope}/${pkg}`), 'lib', ...rest);
      return fsSync.existsSync(`${file}.d.ts`) ? `${file}.d.ts` : path.join(file, 'index.d.ts');
    },
  };
}

/** The features' names, of the module itself. */
async function featuresOf(root) {
  const all = await import(pathToFileURL(path.join(root, 'packages/struct/plugin/lib/default.js')));
  const isFeature = (v) => typeof v === 'object' && typeof v?.id === 'string' && typeof v.title === 'string';
  return Object.keys(all).filter((name) => isFeature(all[name]));
}

/** Every file's text and names, by its name. */
export async function viewTypes({ root, version }) {
  const lib = path.join(root, 'distributions/molstar/lib');
  const given = workspace(root);
  const view = rollTypes({
    ...given,
    // (`panels` is the module's alone: the global's says so when it is called)
    outputs: outputsOf(version).map((o) => (o.entry ? { ...o, entry: path.join(lib, 'index.d.ts') } : o)),
    stops: stops(await featuresOf(root)),
    renames,
  });
  const seq = rollTypes({
    ...given,
    stops: NodeStop,
    renames: NodeName,
    outputs: [
      {
        file: 'molstar-seq.d.ts',
        entry: path.join(lib, 'seq.d.ts'),
        first: ['mountSequence'],
        head: headOf(version, 'molstar-seq.js', ': a sequence alone.'),
      },
    ],
  });
  return new Map([...view, ...seq]);
}
