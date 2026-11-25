/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `component` feature (plugin › Scene › Components): a component is what it selects, a target with a label and
// tags, compiled into the engine's component cell so a switch re-resolves it.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginContext } from '@molstar/plugin/context';
import { StructureComponent } from '@molstar/plugin/state/transforms/structure/selection';
import { codedError } from '../../engine/errors.js';
import type { StructSceneModel } from '../../models/scene.js';
import {
  Changed,
  cellOf,
  nodeOf,
  removeCell,
  setCellVisible,
  Unchanged,
  updateCellParams,
} from '../../models/scene-edit.js';
import {
  optional,
  type SceneCommand,
  type SceneFeature,
  type SceneFeatureContext,
} from '../../models/scene-feature.js';
import type { Ref } from '../../models/scene-types.js';
import {
  type Address,
  type ComponentType,
  compileAddress,
  componentKey,
  readTarget,
  type Target,
  type TargetInput,
  targetFromTags,
  targetOfType,
  targetTag,
  withoutTargetTag,
} from './target.js';

export { readTarget, type Address, type Target, type TargetInput } from './target.js';

interface ComponentParams {
  type: ComponentType;
  nullIfEmpty?: boolean;
  label: string;
}

/** A component node's target: its tag, else what its params give back. */
export function componentTarget(engine: PluginContext, ref: Ref): Target | undefined {
  const cell = engine.state.data.cells.get(ref);
  if (!cell || cell.transform.transformer !== StructureComponent) return undefined;
  return targetFromTags(cell.transform.tags) ?? targetOfType((cell.transform.params as ComponentParams).type);
}

/** The structures a target applies to (F-STRUCT-8): those it or the call names, else the current ones. */
export function targetStructures(scene: StructSceneModel, target: Target, named?: readonly Ref[]): readonly Ref[] {
  const names = named ?? (Array.isArray(target.structures) ? (target.structures as readonly Ref[]) : undefined);
  const refs = scene.resolveStructures(names).refs;
  if (refs.length === 0) throw codedError('struct.target.no-structure', 'No structure to apply it to');
  return refs;
}

/** A node's target compiled, or the component type of `address`. */
function compile(engine: PluginContext, address: Address): ComponentType {
  return compileAddress(address, (ref) => componentTarget(engine, ref));
}

/**
 * The component of `target` in each structure: the existing one where the same normalized target is (F-COMP-1), else
 * a new one; a node target naming a component is that component.
 */
export async function ensureComponents(
  ctx: SceneFeatureContext,
  input: TargetInput,
  options: { label?: string; structures?: readonly Ref[]; tags?: readonly string[] } = {},
): Promise<{ refs: Ref[]; added: Ref[] }> {
  const { engine } = ctx;
  const scene = ctx.models.scene;
  const target = readTarget(input);
  if ('node' in target.select) {
    const node = scene.get(target.select.node);
    if (node?.kind === 'component') return { refs: [node.id], added: [] };
    if (node?.kind === 'structure')
      return ensureComponents(ctx, { select: { all: true } }, { ...options, structures: [node.id] });
    throw codedError('struct.scene.not-found', `No component or structure '${target.select.node}'`);
  }
  const type = compile(engine, target.select);
  const key = componentKey(type);
  const refs: Ref[] = [];
  const added: Ref[] = [];
  for (const structure of targetStructures(scene, target, options.structures)) {
    const existing = scene
      .children(structure, 'components')
      .value.find((c) => componentKey((cellOf(engine, c.id).transform.params as ComponentParams).type) === key);
    if (existing) {
      refs.push(existing.id);
      continue;
    }
    const tag = targetTag(target);
    const params: ComponentParams = {
      type,
      nullIfEmpty: ctx.config.scene.switch.emptyComponents === 'remove',
      label: options.label ?? '',
    };
    const tags = [...(options.tags ?? []), ...(tag ? [tag] : [])];
    const parent = componentParent(engine, structure);
    const b = engine.build();
    const sel = b.to(parent).apply(StructureComponent, params as never, { tags });
    await b.commit();
    refs.push(sel.ref);
    added.push(sel.ref);
  }
  return { refs, added };
}

/** Components hang under a structure's conformation transform when it has one (the structure's last decorator). */
export function componentParent(engine: PluginContext, structure: Ref): Ref {
  const state = engine.state.data;
  let ref = structure;
  for (;;) {
    const children = state.tree.children.get(ref);
    let next: Ref | undefined;
    if (children) {
      for (const c of children.values()) {
        if (state.cells.get(c)?.transform.transformer.definition.isDecorator) next = c;
      }
    }
    if (!next) return ref;
    ref = next;
  }
}

export function componentCommands(ctx: SceneFeatureContext): SceneCommand[] {
  const { engine } = ctx;
  const scene = () => ctx.models.scene;

  const add: SceneCommand<{ target: TargetInput; label?: string; structures?: readonly Ref[] }, { ref: Ref }> = {
    id: 'component.add',
    title: 'Add component',
    category: 'Component',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({ target: PD.Text(''), label: optional(PD.Text('')) }),
    async run(args) {
      const { refs, added } = await ensureComponents(ctx, args.target, {
        label: args.label,
        structures: args.structures,
      });
      const data = { ref: refs[0] };
      if (added.length === 0) return { ...Unchanged('The component already exists'), data };
      return { ...Changed(`Added ${added.length === 1 ? 'a component' : `${added.length} components`}`), data };
    },
  };

  const modify: SceneCommand<{ ref: Ref; by: 'union' | 'subtract' | 'intersect'; target?: TargetInput }> = {
    id: 'component.modify',
    title: 'Modify component',
    category: 'Component',
    effect: 'commit',
    params: () => ({
      ref: PD.Text(''),
      by: PD.Select('union', PD.arrayToOptions(['union', 'subtract', 'intersect'] as const)),
      target: optional(PD.Text('')),
    }),
    async run(args) {
      nodeOf(scene(), args.ref, ['component'], 'component');
      if (args.target === undefined) {
        throw codedError(
          'struct.component.no-target',
          'Nothing to modify by: give a target (the selection is not composed)',
        );
      }
      const current = componentTarget(engine, args.ref)!;
      const by = readTarget(args.target);
      const next = modifyTarget(current, args.by, by);
      if (!next) return Unchanged(`The component already ${args.by === 'union' ? 'includes' : 'excludes'} it`);
      const cell = cellOf(engine, args.ref);
      const params = { ...(cell.transform.params as ComponentParams), type: compile(engine, next.select) };
      const tag = targetTag(next);
      const tags = [...withoutTargetTag(cell.transform.tags), ...(tag ? [tag] : [])];
      const b = engine.build();
      // params and tags in one edit: the builder's tagged update (it has no public form for an existing cell)
      (b.to(args.ref) as unknown as { updateTagged(p: object, t: string[]): void }).updateTagged(params, tags);
      await b.commit();
      return Changed(`Modified the component (${args.by})`);
    },
  };

  const rename: SceneCommand<{ ref: Ref; label: string }> = {
    id: 'component.rename',
    title: 'Rename component',
    category: 'Component',
    effect: 'commit',
    params: () => ({ ref: PD.Text(''), label: PD.Text('') }),
    async run(args) {
      nodeOf(scene(), args.ref, ['component'], 'component');
      const params = cellOf(engine, args.ref).transform.params as ComponentParams;
      if (!(await updateCellParams(engine, args.ref, { ...params, label: args.label }))) {
        return Unchanged(`The component is already named '${args.label}'`);
      }
      return Changed(`Renamed to '${args.label}'`);
    },
  };

  const setVisibility: SceneCommand<{ ref: Ref; visible: boolean }> = {
    id: 'component.set-visibility',
    title: 'Set component visibility',
    category: 'Component',
    effect: ctx.config.scene.visibilityUndoable ? 'commit' : 'view',
    params: () => ({ ref: PD.Text(''), visible: PD.Boolean(true) }),
    async run(args) {
      const node = nodeOf(scene(), args.ref, ['component'], 'component');
      if (!setCellVisible(engine, args.ref, args.visible)) {
        return Unchanged(`'${node.label}' is already ${args.visible ? 'shown' : 'hidden'}`);
      }
      return Changed(`${args.visible ? 'Shown' : 'Hidden'} '${node.label}'`);
    },
  };

  const remove: SceneCommand<{ ref: Ref }> = {
    id: 'component.remove',
    title: 'Remove component',
    category: 'Component',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({ ref: PD.Text('') }),
    async run(args) {
      const node = nodeOf(scene(), args.ref, ['component'], 'component');
      await removeCell(engine, args.ref);
      return Changed(`Removed '${node.label}'`);
    },
  };

  const list: SceneCommand<{ structure?: Ref }, readonly { ref: Ref; label: string; target: Target }[]> = {
    id: 'component.list',
    title: 'List components',
    category: 'Component',
    effect: 'read',
    safe: true,
    params: () => ({ structure: optional(PD.Text('')) }),
    async run(args) {
      const s = scene();
      const structures = args.structure ? [nodeOf(s, args.structure, ['structure'], 'structure').id] : s.current.value;
      const data = structures.flatMap((id) =>
        s.children(id, 'components').value.map((c) => ({
          ref: c.id,
          label: c.label,
          target: componentTarget(engine, c.id)!,
        })),
      );
      return { data, message: `${data.length} component${data.length === 1 ? '' : 's'}` };
    },
  };

  return [add, modify, rename, setVisibility, remove, list];
}

/**
 * A component's target combined with another (F-COMP-2): a flat union or subtraction list, never atoms edited in
 * place; undefined when it changes nothing (a target already included, already subtracted).
 */
export function modifyTarget(
  current: Target,
  by: 'union' | 'subtract' | 'intersect',
  other: Target,
): Target | undefined {
  const same = (a: Address, b: Address) => JSON.stringify(a) === JSON.stringify(b);
  const sel = current.select;
  if (same(sel, other.select))
    return by === 'subtract' ? { ...current, select: { combine: 'subtract', of: [sel, other.select] } } : undefined;
  if ('combine' in sel && sel.combine === by) {
    if (by !== 'subtract' && sel.of.some((a) => same(a, other.select))) return undefined;
    if (by === 'subtract' && sel.of.slice(1).some((a) => same(a, other.select))) return undefined;
    return { ...current, select: { combine: by, of: [...sel.of, other.select] } };
  }
  return { ...current, select: { combine: by, of: [sel, other.select] } };
}

export const Component: SceneFeature = {
  id: 'component',
  title: 'Components',
  depends: ['scene'],
  commands: componentCommands,
};
