/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `representation` feature: show a target as a type, update one param by its path, remove, the eye. Colors,
// themes and style layers are the looks' (`representation.color*`, `representation.*-layer`).

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { nearest } from '@molstar/core/util/nearest';
import { deepEqual } from '@molstar/core/util/object';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { PluginRegistryEntry } from '@molstar/engine/spec';
import { BallAndStick } from '@molstar/engine/registry/structure/ball-and-stick';
import { Cartoon } from '@molstar/engine/registry/structure/cartoon';
import { Spacefill } from '@molstar/engine/registry/structure/spacefill';
import { createStructureRepresentationParams } from '@molstar/engine/state/helpers/structure-representation-params';
import { StructureRepresentation3D } from '@molstar/engine/state/transforms/structure/representation';
import { codedError } from '../../reporting/errors.js';
import {
  Changed,
  cellOf,
  commitChecked,
  nodeOf,
  removeCell,
  sameValue,
  setCellVisible,
  Unchanged,
  updateCellParams,
} from '../../models/scene-edit.js';
import type { Cmd } from '../../commands/table.js';
import type { CommandPreset } from '@molstar/ui/commands/types';
import type { StructCommand } from '../../commands/types.js';
import { lazyCommands } from '../../commands/lazy.js';
import { ensureLookNames } from '../look/index.js';
import { LazyRepresentations } from '../look/lazy.js';
import { childDefinition, currentDefinition, optional, setParamPath } from '../../models/scene-edit.js';
import { type BuiltInFeature, featureWithOptions, type StructFeature, type StructFeatureContext } from '../../spec.js';
import type { Ref } from '../../models/scene-types.js';
import { ensureComponents, type TargetInput } from '../component/index.js';

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /** "Show [target] as [type]": the target's component, made if it is not there. */
    /** `label`: the name of the component it makes for the target (none there yet: v5's "component with representation"). */
    /** `replace`: the component's representations of other types removed (the Selection panel's Replace). */
    'representation.set': Cmd<{
      target: TargetInput;
      type: string;
      params?: object;
      label?: string;
      replace?: boolean;
    }>;
    /** The changed path; a slider coalesces to one step by `ref` + `path`. */
    'representation.update': Cmd<{ ref: Ref; path: string; value: unknown }>;
    'representation.remove': Cmd<{ ref: Ref }>;
    'representation.set-visibility': Cmd<{ ref: Ref; visible: boolean }>;
    /** The selection bar's Hide: the target made invisible as a transparency layer (its structures' looks). */
    'representation.hide': Cmd<{ target: TargetInput }>;
    /** Takes back what hid the target: its hide layers, else a `clear` where a wider hide covers it. */
    'representation.show': Cmd<{ target: TargetInput }>;
  }
}

/** The mapped params a form picks from the look's catalog, and the names each registers (`ensureLookNames`). */
const CatalogKinds: Readonly<Record<string, 'representations' | 'colorThemes' | 'sizeThemes'>> = {
  type: 'representations',
  colorTheme: 'colorThemes',
  sizeTheme: 'sizeThemes',
};

/** What else a person calls a type. */
const TypeWords: Readonly<Record<string, readonly string[]>> = {
  cartoon: ['ribbon'],
  'ball-and-stick': ['sticks'],
  spacefill: ['space filling', 'cpk', 'spheres'],
};

type ReprParams = { type: { name: string; params: object } } & Record<string, unknown>;

export function representationCommands(ctx: StructFeatureContext): StructCommand[] {
  const { engine } = ctx;
  const scene = () => ctx.models.scene;

  /** A representation type's params over the first current structure (v5's form); none without one. */
  const typeParams = (type: string) => {
    const registry = engine.representation.structure.registry;
    const ref = scene().current.value[0];
    const data = ref ? scene().structureData(ref) : undefined;
    if (!data || !registry.has(type)) return undefined;
    return PD.Group(registry.get(type).getParams(engine.representation.structure.themes, data));
  };

  /** A type by a page's part's and MolViewSpec's name for it too: `ball_and_stick`, `sticks`, `surface`. */
  const typeNamed = (type: string): string => {
    if (engine.representation.structure.registry.has(type) || type in LazyRepresentations) return type;
    if (type === 'sticks') return 'ball-and-stick';
    return type === 'surface' ? 'molecular-surface' : type.replaceAll('_', '-');
  };

  /** "Show as <type>" for every type registered or loaded on first use, each the same object at every reading. */
  const ways = new Map<string, CommandPreset>();
  const typeWays = () => {
    const { registry } = engine.representation.structure;
    const labels = new Map(registry.types.map(([name, label]) => [name, label]));
    for (const [name, r] of Object.entries(LazyRepresentations)) if (!labels.has(name)) labels.set(name, r.label);
    return [...labels].map(([type, title]) => {
      let way = ways.get(type);
      if (way?.title !== title) {
        way = { id: type, title, values: { type }, ...(TypeWords[type] ? { keywords: TypeWords[type] } : {}) };
        ways.set(type, way);
      }
      return way;
    });
  };

  const set: StructCommand<{
    target: TargetInput;
    type: string;
    params?: object;
    label?: string;
    replace?: boolean;
  }> = {
    id: 'representation.set',
    nothing: 'nothing was shown',
    needs: ['loaded-structure'],
    title: 'Show as',
    category: 'Representation',
    // a row per type, found by its name ("spacefill"): the target is asked for (plugin › Commands, Priority and aliases)
    presets: () => typeWays(),
    effect: 'commit',
    reshapesScene: true,
    // the type's own params as a group (v5's, every one; in the menu's Options fold), made again for another type
    params: (_c, values) => ({
      target: PD.Value<TargetInput>(''),
      type: PD.Text('cartoon'),
      params: optional(
        typeParams(typeof values?.type === 'string' ? typeNamed(values.type) : 'cartoon') ?? PD.Value<object>({}),
      ),
      label: optional(PD.Text('')),
      replace: optional(PD.Boolean(false)),
    }),
    reshapes: ['type'],
    async run(given) {
      const args = { ...given, type: typeNamed(given.type) };
      // a type that loads on first use (the surfaces) is registered before it is asked for
      await ensureLookNames(ctx.config, { representations: [args.type] });
      const { registry } = engine.representation.structure;
      if (!registry.has(args.type)) {
        const names = [...new Set([...registry.types.map(([name]) => name), ...Object.keys(LazyRepresentations)])];
        const near = nearest(args.type, names);
        throw codedError(
          'struct.representation.unknown-type',
          `No representation type '${given.type}'. ${near ? `Did you mean '${near}'?` : `There is ${names.join(', ')}`}`,
          undefined,
          undefined,
          { field: 'type', allowed: names },
        );
      }
      const { refs, added: components } = await ensureComponents(
        ctx,
        args.target,
        args.label ? { label: args.label } : {},
      );
      let added = 0;
      let updated = 0;
      // Replace: the other types go once the type is there, in the same step
      const drop: string[] = [];
      for (const component of refs) {
        const existing = scene()
          .children(component)
          .value.filter((n) => {
            if (n.kind !== 'representation') return false;
            const same = (cellOf(engine, n.id).transform.params as ReprParams).type.name === args.type;
            if (!same && args.replace) drop.push(n.id);
            return same;
          })[0];
        const data = cellOf(engine, component).obj?.data as Structure | undefined;
        const desired = createStructureRepresentationParams(engine, data, {
          type: args.type as never,
          typeParams: args.params as never,
        }) as unknown as ReprParams;
        if (existing) {
          const params = cellOf(engine, existing.id).transform.params as ReprParams;
          if (!args.params || sameValue(params.type.params, { ...params.type.params, ...args.params })) continue;
          const next = { ...params, type: { ...params.type, params: { ...params.type.params, ...args.params } } };
          if (await updateCellParams(engine, existing.id, next)) updated++;
          continue;
        }
        const make = engine
          .build()
          .to(component)
          .apply(StructureRepresentation3D, desired as never);
        await commitChecked(engine, make, { created: [make.ref] });
        added++;
      }
      if (drop.length) {
        const b = engine.build();
        for (const ref of drop) b.delete(ref);
        await b.commit();
      }
      if (added + updated + drop.length + components.length === 0) return Unchanged(`Already shown as ${args.type}`);
      // the step says what was done to what (plugin › History, Step labels)
      const type = engine.representation.structure.registry.get(args.type)?.label ?? args.type;
      // the step's words, loaded with the first step that needs them (off the app's start)
      const { nodeWords, StepWords, targetWords } = await import('../../commands/step-words.js');
      const label = StepWords.showAs(targetWords(args.target, nodeWords(ctx.models.scene)), type);
      return { ...Changed(`Shown as ${args.type}`), label, target: '' };
    },
  };

  const update: StructCommand<{ ref: Ref; path: string; value: unknown }> = {
    id: 'representation.update',
    needs: ['loaded-structure'],
    title: 'Update representation',
    category: 'Representation',
    effect: 'commit',
    coalesce: 'representation.update',
    params: () => ({ ref: PD.Text(''), path: PD.Text(''), value: PD.Value<unknown>(undefined) }),
    async run(args) {
      const node = nodeOf(scene(), args.ref, ['representation'], 'representation');
      // a type or theme picked from the catalog may load on first use (plugin › Themes › Catalog): registered before
      // its option is looked up; a whole choice takes its case's defaults under the params it carries (a pick made
      // before it loaded carries none)
      const top = args.path.split('.')[0];
      const chosen =
        args.path === `${top}.name`
          ? args.value
          : args.path === top
            ? (args.value as { name?: string } | undefined)?.name
            : undefined;
      const picked = typeof chosen === 'string' && Object.hasOwn(CatalogKinds, top) ? chosen : undefined;
      const s = engine.representation.structure;
      const registryOf = () =>
        top === 'type' ? s.registry : top === 'colorTheme' ? s.themes.colorThemeRegistry : s.themes.sizeThemeRegistry;
      const bad = (message: string) =>
        codedError(RepresentationPathCodes.badValue, message, undefined, undefined, { path: args.path });
      if (picked !== undefined && !registryOf().has(picked)) {
        const missing = await ensureLookNames(ctx.config, { [CatalogKinds[top]]: [picked] });
        // one of the catalog's whose chunk failed: said so (an unknown name falls through to "not one of its choices")
        if (missing.includes(picked) && (await import('../look/choices.js')).inCatalog(top, picked)) {
          throw bad(`'${picked}' could not be loaded: its code failed to load, try again`);
        }
      }
      let { path, value } = args;
      const cell = cellOf(engine, args.ref);
      const definition = currentDefinition(engine, args.ref);
      if (picked !== undefined) {
        const mapped = definition?.[top] as PD.Mapped<PD.NamedParams> | undefined;
        const now = (cell.transform.params as Record<string, { name?: string } | undefined>)[top]?.name;
        if (mapped?.type === 'mapped' && picked !== now && !mapped.select.options.some(([v]) => v === picked)) {
          // registered, yet not among the choices the data has: said plainly (a pick a cheap check could not rule out)
          const label = (registryOf().has(picked) ? registryOf().get(picked)?.label : undefined) ?? picked;
          throw bad(`${label} doesn't apply to this structure`);
        }
        if (path === top && mapped?.type === 'mapped') {
          const choice = mapped.map(picked);
          const defaults = choice.type === 'group' ? (PD.getDefaultValues(choice.params) as object) : {};
          const given = (value as { params?: object } | undefined)?.params ?? {};
          value = { name: picked, params: { ...defaults, ...given } };
        }
      }
      const set = setPath(cell.transform.params as object, definition, path, value);
      const next =
        top === 'type' ? followSizeTheme(s, definition, cell.transform.params as Params, set as Params) : set;
      const said = updateSentence(scene().get(node.parent ?? '')?.label ?? node.label, definition, path, next);
      if (!(await updateCellParams(engine, args.ref, next))) return Unchanged(`${said.unchanged}`);
      return Changed(said.changed);
    },
  };

  const remove: StructCommand<{ ref: Ref }> = {
    id: 'representation.remove',
    needs: ['loaded-structure'],
    title: 'Remove representation',
    category: 'Representation',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({ ref: PD.Text('') }),
    async run(args) {
      const node = nodeOf(scene(), args.ref, ['representation'], 'representation');
      await removeCell(engine, args.ref);
      return Changed(`Removed '${node.label}'`);
    },
  };

  const setVisibility: StructCommand<{ ref: Ref; visible: boolean }> = {
    id: 'representation.set-visibility',
    needs: ['loaded-structure'],
    title: 'Set representation visibility',
    category: 'Representation',
    effect: ctx.config.scene.visibilityUndoable ? 'commit' : 'view',
    params: () => ({ ref: PD.Text(''), visible: PD.Boolean(true) }),
    async run(args) {
      const node = nodeOf(scene(), args.ref, ['representation'], 'representation');
      if (!setCellVisible(engine, args.ref, args.visible)) {
        return Unchanged(`'${node.label}' is already ${args.visible ? 'shown' : 'hidden'}`);
      }
      return Changed(`${args.visible ? 'Shown' : 'Hidden'} '${node.label}'`);
    },
  };

  return [set, update, remove, setVisibility];
}

/**
 * A representation update in the person's terms (plugin › Commands › Results: a sentence, never a param path): a type
 * or theme switch names the choice ("Polymer shown as Ball & Stick", "Polymer colored by Uniform"), any other edit the
 * param's label ("Polymer: Opacity changed").
 */
export function updateSentence(
  what: string,
  definition: PD.Params | undefined,
  path: string,
  next: object,
): { changed: string; unchanged: string } {
  const keys = path.split('.');
  const top = keys[0];
  const choice = (next as Record<string, { name?: string }>)[top]?.name;
  const mapped = definition?.[top] as PD.Mapped<PD.NamedParams> | undefined;
  const optionLabel = () => mapped?.select?.options.find(([v]) => v === choice)?.[1] ?? choice;
  if ((keys.length === 1 || (keys.length === 2 && keys[1] === 'name')) && mapped?.type === 'mapped') {
    const verb =
      top === 'type'
        ? 'shown as'
        : top === 'colorTheme'
          ? 'colored by'
          : top === 'sizeTheme'
            ? 'sized by'
            : `${mapped.label ?? top}:`;
    return { changed: `${what} ${verb} ${optionLabel()}`, unchanged: `${what} is already ${verb} ${optionLabel()}` };
  }
  let def: PD.Any | PD.Params | undefined = definition;
  let obj: unknown = next;
  for (const k of keys) {
    def = def && childDefinition(def, obj as Record<string, unknown>, k);
    obj = (obj as Record<string, unknown> | undefined)?.[k];
  }
  const leaf = keys.at(-1)!;
  const label =
    (def as PD.Any | undefined)?.label ??
    leaf.replace(/([a-z])([A-Z])/g, '$1 $2').replace(/^./, (c) => c.toUpperCase());
  return { changed: `${what}: ${label} changed`, unchanged: `${what}: ${label} is already that` };
}

type Params = { readonly type?: { name?: string }; readonly sizeTheme?: { name?: string; params?: object } };

/**
 * A new type's size theme (plugin › Scene › Commands): the size theme that was the old type's own default becomes the
 * new type's (a cartoon's uniform, a spacefill's physical), so a switched type draws as Show as draws it; one chosen on
 * purpose (another theme, or the default's params changed) stays.
 */
export function followSizeTheme(
  s: {
    readonly registry: { has(n: string): boolean; get(n: string): { defaultSizeTheme: { name: string; props?: {} } } };
  },
  definition: PD.Params | undefined,
  before: Params,
  after: Params,
): Params {
  const was = before.type?.name;
  const now = after.type?.name;
  const size = after.sizeTheme;
  const def = definition?.sizeTheme as PD.Mapped<PD.NamedParams> | undefined;
  if (!was || !now || was === now || !size?.name || def?.type !== 'mapped') return after;
  if (!s.registry.has(was) || !s.registry.has(now)) return after;
  const own = (d: { name: string; props?: {} }) => {
    if (!d.name || !def.select.options.some(([v]) => v === d.name)) return undefined;
    const choice = def.map(d.name);
    const defaults = choice.type === 'group' ? (PD.getDefaultValues(choice.params) as object) : {};
    return { name: d.name, params: { ...defaults, ...d.props } };
  };
  const old = own(s.registry.get(was).defaultSizeTheme);
  const fresh = own(s.registry.get(now).defaultSizeTheme);
  if (!old || !fresh || old.name === fresh.name) return after;
  if (size.name !== old.name || !deepEqual(size.params ?? {}, old.params)) return after;
  return { ...after, sizeTheme: fresh };
}

/** `representation.update`'s path into a cell's params (plugin › Scene › Commands): `setParamPath`'s, its codes ours. */
export function setPath(params: object, definition: PD.Params | undefined, path: string, value: unknown): object {
  return setParamPath(params, definition, path, value, RepresentationPathCodes);
}

const RepresentationPathCodes = {
  noPath: 'struct.representation.no-path',
  badValue: 'struct.representation.bad-value',
} as const;

export interface RepresentationOptions {
  /** The representation types' engine entries; default cartoon, ball-and-stick, spacefill. */
  readonly types?: readonly PluginRegistryEntry[];
}

export function representationFeature(options: RepresentationOptions = {}): StructFeature {
  return {
    id: 'representation',
    title: 'Representations',
    depends: ['scene', 'component'],
    engine: { registry: options.types ?? [Cartoon, BallAndStick, Spacefill] },
    commands: (ctx) => [...representationCommands(ctx), ...hideStubs(ctx)],
  };
}

/** `representation.hide` and `.show`: their stubs here, their code a chunk (`hide.ts`, plugin › Commands › Lazy). */
function hideStubs(ctx: StructFeatureContext): StructCommand[] {
  const stub = (id: string, title: string) => ({
    id,
    title,
    category: 'Representation',
    effect: 'commit' as const,
    needs: ['loaded-structure', 'look'],
    params: () => ({ target: PD.Value<TargetInput>('selection') }),
  });
  return lazyCommands(
    [stub('representation.hide', 'Hide'), stub('representation.show', 'Show')],
    () => import('./hide.js'),
    (m) => m.hideRuns(ctx),
  );
}

export const Representation: BuiltInFeature<RepresentationOptions> = featureWithOptions<RepresentationOptions>(
  representationFeature(),
  { types: optional(PD.Value<readonly PluginRegistryEntry[]>([])) },
  (_, o) => representationFeature(o),
);
