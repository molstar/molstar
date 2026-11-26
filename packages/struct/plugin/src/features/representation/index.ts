/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `representation` feature: show a target as a type, update one param by its path, remove, the eye. Colors,
// themes and style layers are the looks' (`representation.color*`, `representation.*-layer`).

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { PluginRegistryEntry } from '@molstar/plugin/spec';
import { BallAndStick } from '@molstar/plugin/registry/structure/ball-and-stick';
import { Cartoon } from '@molstar/plugin/registry/structure/cartoon';
import { Spacefill } from '@molstar/plugin/registry/structure/spacefill';
import { createStructureRepresentationParams } from '@molstar/plugin/state/helpers/structure-representation-params';
import { StructureRepresentation3D } from '@molstar/plugin/state/transforms/structure/representation';
import { codedError } from '../../reporting/errors.js';
import {
  Changed,
  cellOf,
  nodeOf,
  removeCell,
  sameValue,
  setCellVisible,
  Unchanged,
  updateCellParams,
} from '../../models/scene-edit.js';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import { lazyCommands } from '../../commands/lazy.js';
import { optional } from '../../models/scene-edit.js';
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

  const set: StructCommand<{
    target: TargetInput;
    type: string;
    params?: object;
    label?: string;
    replace?: boolean;
  }> = {
    id: 'representation.set',
    needs: ['loaded-structure'],
    title: 'Show as',
    category: 'Representation',
    effect: 'commit',
    reshapesScene: true,
    // the type's own params as a group (v5's, every one; in the menu's Options fold), made again for another type
    params: (_c, values) => ({
      target: PD.Value<TargetInput>(''),
      type: PD.Text('cartoon'),
      params: optional(typeParams(typeof values?.type === 'string' ? values.type : 'cartoon') ?? PD.Value<object>({})),
      label: optional(PD.Text('')),
      replace: optional(PD.Boolean(false)),
    }),
    reshapes: ['type'],
    async run(args) {
      if (!engine.representation.structure.registry.has(args.type)) {
        throw codedError('struct.representation.unknown-type', `No representation type '${args.type}'`);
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
        if (args.replace)
          for (const n of scene().children(component).value)
            if (
              n.kind === 'representation' &&
              (cellOf(engine, n.id).transform.params as ReprParams).type.name !== args.type
            )
              drop.push(n.id);
        const data = cellOf(engine, component).obj?.data as Structure | undefined;
        const desired = createStructureRepresentationParams(engine, data, {
          type: args.type as never,
          typeParams: args.params as never,
        }) as unknown as ReprParams;
        const existing = scene()
          .children(component)
          .value.find(
            (n) =>
              n.kind === 'representation' &&
              (cellOf(engine, n.id).transform.params as ReprParams).type.name === args.type,
          );
        if (existing) {
          const params = cellOf(engine, existing.id).transform.params as ReprParams;
          if (!args.params || sameValue(params.type.params, { ...params.type.params, ...args.params })) continue;
          const next = { ...params, type: { ...params.type, params: { ...params.type.params, ...args.params } } };
          if (await updateCellParams(engine, existing.id, next)) updated++;
          continue;
        }
        await engine
          .build()
          .to(component)
          .apply(StructureRepresentation3D, desired as never)
          .commit();
        added++;
      }
      if (drop.length) {
        const b = engine.build();
        for (const ref of drop) b.delete(ref);
        await b.commit();
      }
      if (added + updated + drop.length + components.length === 0) return Unchanged(`Already shown as ${args.type}`);
      return Changed(`Shown as ${args.type}`);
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
      const cell = cellOf(engine, args.ref);
      const definition = cell.params?.definition;
      const next = setPath(cell.transform.params as object, definition, args.path, args.value);
      const said = updateSentence(scene().get(node.parent ?? '')?.label ?? node.label, definition, args.path, next);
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

/**
 * `params` with the value at `path` (dot-separated) replaced. A mapped param's `name` changed starts its `params` from
 * the new choice's defaults (the type's, a theme's), read from the cell's definition; a path that is not there is
 * `struct.representation.no-path`.
 */
export function setPath(params: object, definition: PD.Params | undefined, path: string, value: unknown): object {
  const keys = path.split('.');
  const go = (obj: Record<string, unknown>, def: PD.Any | PD.Params | undefined, i: number): object => {
    const k = keys[i];
    if (!(k in obj)) throw codedError('struct.representation.no-path', `No param '${path}'`);
    const childDef = childDefinition(def, obj, k);
    if (i === keys.length - 1) {
      const out: Record<string, unknown> = { ...obj, [k]: value };
      const mapped = def && (def as PD.Any).type === 'mapped' ? (def as PD.Mapped<PD.NamedParams>) : undefined;
      if (k === 'name' && mapped && value !== obj.name) {
        const choice = mapped.map(value as string);
        out.params = choice.type === 'group' ? PD.getDefaultValues(choice.params) : choice.defaultValue;
      }
      return out;
    }
    const child = obj[k];
    if (!child || typeof child !== 'object') throw codedError('struct.representation.no-path', `No param '${path}'`);
    return { ...obj, [k]: go(child as Record<string, unknown>, childDef, i + 1) };
  };
  return go(params as Record<string, unknown>, definition, 0);
}

function childDefinition(
  def: PD.Any | PD.Params | undefined,
  obj: Record<string, unknown>,
  key: string,
): PD.Any | PD.Params | undefined {
  if (!def) return undefined;
  // a params record has no string `type` (its `type` key, if any, is a param)
  const any = def as PD.Any;
  if (any.type === 'group') return (any as PD.Group<PD.Params>).params[key];
  if (any.type === 'mapped')
    return key === 'params' ? (any as PD.Mapped<PD.NamedParams>).map(obj.name as string) : undefined;
  if (typeof any.type === 'string') return undefined;
  return (def as PD.Params)[key];
}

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
