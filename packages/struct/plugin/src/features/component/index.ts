/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `component` feature (plugin › Scene › Components): a component is what it selects, a target with a label and
// tags, compiled into the engine's component cell so a switch re-resolves it.

import { isWhereData, whereWords } from '../../selection/where-words.js';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginContext } from '@molstar/engine/context';
import { StructureComponent } from '@molstar/engine/state/transforms/structure/selection';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand, StructResult } from '../../commands/types.js';
import { type HiddenContent, HiddenContentsTag, hiddenContentsOf, type StructSceneModel } from '../../models/scene.js';
import {
  Changed,
  cellOf,
  nodeOf,
  optional,
  removeCell,
  setCellVisible,
  Unchanged,
  updateCellParams,
} from '../../models/scene-edit.js';
import { entitiesRowSelect, entityRows, hiddenLeaves, surveyStructure } from '../../models/scene-facts.js';
import { noStructure } from '../../models/scene-current.js';
import type { Ref, SceneFacts, ScenePart } from '../../models/scene-types.js';
import { nodeWords, targetWords } from '../../commands/step-words.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import {
  type Address,
  type ComponentType,
  componentKey,
  componentTargetOf,
  readTarget,
  readsWords,
  type Target,
  type TargetInput,
  targetTag,
  toExpression,
  withoutTargetTag,
} from './target.js';
import { compileTarget, drawnTarget, readerCompile } from './compile.js';
import {
  compileHidden,
  compileLess,
  followHidden,
  hiddenAtoms,
  hiddenOf,
  holdsAnyOf,
  keptTag,
  layerHiddenAtoms,
  revealed,
  withCopies,
} from './hidden.js';
import { decoratedParent, setPlacement } from '../../engine/decorators.js';

export { compileTarget, drawnTarget, readerCompile } from './compile.js';
export { readTarget, type Address, type Target, type TargetInput } from './target.js';

/**
 * What `contents.get` answers: a structure's facts and its entities with their chains, each with its eye. A chain's `id`
 * and `label` (here and in `facts`) are data, as the file has them, to find or select it by: what puts one in a line of
 * words cleans it (`nameInWords`). An entity's `label` is words.
 */
export interface StructureContents {
  readonly facts: SceneFacts;
  readonly entities: readonly {
    readonly id: Ref;
    readonly label: string;
    readonly kind: string;
    /** Nothing of it is hidden; `partly`: some of it is, how much is not. */
    readonly visible: boolean;
    readonly partly?: ScenePart;
    readonly chains: readonly {
      readonly id: Ref;
      readonly label: string;
      readonly visible: boolean;
      readonly partly?: ScenePart;
    }[];
  }[];
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /**
     * A new component each time (v5's `checkExisting`, default false); with `checkExisting`, a duplicate (the same
     * structure and normalized target) returns the existing one, `changed: false`. `@<component>` is that component.
     */
    'component.add': Cmd<
      { target: TargetInput; label?: string; structures?: readonly Ref[]; checkExisting?: boolean },
      { ref: Ref }
    >;
    'component.modify': Cmd<{ ref: Ref; by: 'union' | 'subtract' | 'intersect'; target?: TargetInput }>;
    'component.rename': Cmd<{ ref: Ref; label: string }>;
    'component.set-visibility': Cmd<{ ref: Ref; visible: boolean }>;
    'component.remove': Cmd<{ ref: Ref }>;
    /** Moves a component apart from its structure (v5's conformation transform on any structure node). */
    'component.transform': Cmd<{ ref: Ref; matrix: Mat4 }>;
    'component.reset-transform': Cmd<{ ref: Ref }>;
    'component.list': Cmd<{ structure?: Ref }, readonly { ref: Ref; label: string; target: Target }[]>;
    'contents.get': Cmd<{ structure: Ref }, StructureContents>;
    /** An entity or chain hidden from the structure's components, not removed (F-COMP-5). */
    'contents.set-visibility': Cmd<{ structure: Ref; target: TargetInput; visible: boolean }>;
  }
}

interface ComponentParams {
  type: ComponentType;
  nullIfEmpty?: boolean;
  label: string;
}

/** What a component was made from: its tag, else what its params give back. */
export function componentTarget(engine: PluginContext, ref: Ref): Target | undefined {
  return componentTargetOf(engine, ref);
}

/** The structures a target applies to (F-STRUCT-8): those it or the call names, else the current ones. */
export function targetStructures(scene: StructSceneModel, target: Target, named?: readonly Ref[]): readonly Ref[] {
  const names = named ?? (Array.isArray(target.structures) ? (target.structures as readonly Ref[]) : undefined);
  const refs = scene.resolveStructures(names).refs;
  if (refs.length === 0) throw noStructure(names);
  return refs;
}

/** A target param read: text through the target reader, live parts read now (a component never holds them). */
export function readHeldTarget(ctx: StructFeatureContext, input: TargetInput, structure?: Ref): Target {
  const target = readTarget(input, (t) => ctx.targets.readInput(t));
  // other atoms in each structure: this one's, never another's by its ref
  const per = structure === undefined ? undefined : ctx.targets.snapshotPer(target);
  return per ? (per.get(structure!) ?? { select: { combine: 'union', of: [] } }) : ctx.targets.snapshot(target);
}

/**
 * The component of `target` in each structure: the existing one where the same normalized target is (F-COMP-1), else
 * a new one; a node target naming a component is that component.
 */
export async function ensureComponents(
  ctx: StructFeatureContext,
  input: TargetInput,
  options: {
    label?: string;
    structures?: readonly Ref[];
    tags?: readonly string[];
    /** Reuse a component of the same target (F-COMP-1, the default); false: always a new one (v5's `checkExisting`). */
    reuse?: boolean;
  } = {},
): Promise<{ refs: Ref[]; added: Ref[] }> {
  const { engine } = ctx;
  const scene = ctx.models.scene;
  // what its keywords read attached first (`helix`, `sheet`), as the engine re-resolves the component from it
  await ctx.targets.prepare(input);
  // a component named is that component, whatever `reuse` (read before the snapshot makes it its target); another node
  // (a structure, an Entities row) is its target
  const named = readTarget(input, (t) => ctx.targets.readInput(t));
  // (a place given as data is named by its words: the engine would call it "Component")
  const label = options.label ?? (isWhereData(input) ? whereWords(input) : '');
  if ('node' in named.select) {
    const node = scene.get(named.select.node);
    if (node?.kind === 'component') return { refs: [node.id], added: [] };
  }
  // a keyword of the selection over several structures: each structure's component over its own selection
  const each = ctx.targets.snapshotPer(named);
  if (each) {
    const out = { refs: [] as Ref[], added: [] as Ref[] };
    for (const [structure, t] of each) {
      if (options.structures && !options.structures.includes(structure)) continue;
      const r = await ensureComponents(ctx, t, { ...options, label, structures: [structure] });
      out.refs.push(...r.refs);
      out.added.push(...r.added);
    }
    return out;
  }
  const target = ctx.targets.snapshot(named);
  const other = readerCompile(ctx);
  const key = componentKey(compileTarget(engine, target.select, other));
  const refs: Ref[] = [];
  const added: Ref[] = [];
  for (const structure of targetStructures(scene, target, options.structures)) {
    const existing =
      options.reuse === false
        ? undefined
        : scene
            .children(structure, 'components')
            .value.find(
              (c) =>
                componentKey(compileTarget(engine, drawnTarget(ctx, c.id)!.select, readerCompile(ctx, structure))) ===
                key,
            );
    if (existing) {
      refs.push(existing.id);
      continue;
    }
    const less = hiddenOf(ctx, structure);
    const own = compileTarget(engine, target.select, readerCompile(ctx, structure));
    const tag = less.length ? keptTag(target, own) : targetTag(target, own);
    const params: ComponentParams = {
      type: compileLess(ctx, structure, target.select, less),
      nullIfEmpty: ctx.config.scene.switch.emptyComponents === 'remove',
      label,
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
export const componentParent = decoratedParent;

export function componentCommands(ctx: StructFeatureContext): StructCommand[] {
  const { engine } = ctx;
  const scene = () => ctx.models.scene;

  const add: StructCommand<
    { target: TargetInput; label?: string; structures?: readonly Ref[]; checkExisting?: boolean },
    { ref: Ref }
  > = {
    id: 'component.add',
    nothing: 'nothing was added',
    needs: ['loaded-structure'],
    title: 'Add component',
    category: 'Component',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({
      target: PD.Value<TargetInput>(''),
      label: optional(PD.Text('')),
      structures: optional(PD.Value<readonly Ref[]>([])),
      // v5's option, its default: a component is made each time unless asked to reuse one of the same target
      checkExisting: optional(
        PD.Boolean(false, { description: 'Reuse a component of the same target instead of adding another' }),
      ),
    }),
    async run(args) {
      const { refs, added } = await ensureComponents(ctx, args.target, {
        label: args.label,
        structures: args.structures,
        reuse: args.checkExisting === true,
      });
      const data = { ref: refs[0] };
      if (added.length === 0) return { ...Unchanged('The component already exists'), data };
      return { ...Changed(`Added ${added.length === 1 ? 'a component' : `${added.length} components`}`), data };
    },
  };

  const modify: StructCommand<{ ref: Ref; by: 'union' | 'subtract' | 'intersect'; target?: TargetInput }> = {
    id: 'component.modify',
    needs: ['loaded-structure'],
    title: 'Modify component',
    category: 'Component',
    effect: 'commit',
    params: () => ({
      ref: PD.Text(''),
      by: PD.Select('union', PD.arrayToOptions(['union', 'subtract', 'intersect'] as const)),
      target: optional(PD.Value<TargetInput>('')),
    }),
    async run(args) {
      nodeOf(scene(), args.ref, ['component'], 'component');
      // without a target, by the selection where it is composed (plugin › Selection)
      const input = args.target ?? ('selection' in ctx.models ? 'selection' : undefined);
      if (input === undefined) {
        throw codedError(
          'struct.component.no-target',
          'Nothing to modify by: give a target (the selection is not composed)',
        );
      }
      const current = drawnTarget(ctx, args.ref)!;
      const by = readHeldTarget(ctx, input, scene().structureOf(args.ref));
      const next = modifyTarget(current, args.by, by);
      if (!next) return Unchanged(`The component already ${args.by === 'union' ? 'includes' : 'excludes'} it`);
      const cell = cellOf(engine, args.ref);
      const structure = scene().structureOf(args.ref)!;
      const hidden = hiddenOf(ctx, structure);
      const params = {
        ...(cell.transform.params as ComponentParams),
        type: compileLess(ctx, structure, next.select, hidden),
      };
      const type = compileTarget(engine, next.select, readerCompile(ctx, structure));
      const tag = targetTag(next, type);
      // the params and the target's tag in one edit
      const b = engine.build();
      const to = b.to(args.ref).update(params).to(args.ref).untag(targetTags(cell.transform.tags));
      if (tag) to.tag(tag);
      await b.commit();
      return Changed(`Modified the component (${args.by})`);
    },
  };

  const rename: StructCommand<{ ref: Ref; label: string }> = {
    id: 'component.rename',
    needs: ['loaded-structure'],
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

  const setVisibility: StructCommand<{ ref: Ref; visible: boolean }> = {
    id: 'component.set-visibility',
    needs: ['loaded-structure'],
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

  const remove: StructCommand<{ ref: Ref }> = {
    id: 'component.remove',
    nothing: 'nothing was removed',
    needs: ['loaded-structure'],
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

  const list: StructCommand<{ structure?: Ref }, readonly { ref: Ref; label: string; target: Target }[]> = {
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
          target: drawnTarget(ctx, c.id)!,
        })),
      );
      return { data, message: `${data.length} component${data.length === 1 ? '' : 's'}` };
    },
  };

  const contentsGet: StructCommand<{ structure: Ref }, StructureContents> = {
    id: 'contents.get',
    title: 'Contents',
    category: 'Contents',
    effect: 'read',
    safe: true,
    params: () => ({ structure: PD.Text('') }),
    async run(args) {
      const node = nodeOf(scene(), args.structure, ['structure'], 'structure');
      const survey = surveyStructure(scene().structureData(node.id)!, ctx.config.targets.numbering);
      const rows = entityRows(node, survey, hiddenLeaves(hiddenAtoms(ctx, node.id)));
      const entities = rows.entities.map((e) => {
        const kind =
          survey.facts.entities.find((x) => `${node.id}/entities/${encodeURIComponent(x.id)}` === e.id)?.kind ??
          'unknown';
        const chains = (rows.chains.get(e.id) ?? []).map((c) => ({
          id: c.id,
          label: c.label,
          visible: c.visible,
          ...(c.partly ? { partly: c.partly } : {}),
        }));
        return {
          id: e.id,
          label: e.label,
          kind,
          visible: e.visible,
          ...(e.partly ? { partly: e.partly } : {}),
          chains,
        };
      });
      return { data: { facts: survey.facts, entities }, message: `${entities.length} entities` };
    },
  };

  const contentsSetVisibility: StructCommand<{ structure: Ref; target: TargetInput; visible: boolean }> = {
    id: 'contents.set-visibility',
    needs: ['loaded-structure'],
    title: 'Set contents visibility',
    category: 'Contents',
    effect: 'commit',
    params: () => ({ structure: PD.Text(''), target: PD.Value<TargetInput>(''), visible: PD.Boolean(true) }),
    async run(args, _c, signal, options) {
      const node = nodeOf(scene(), args.structure, ['structure'], 'structure');
      const content = withCopies(ctx, node.id, contentOf(ctx, node.id, args.target));
      const structureCell = cellOf(engine, node.id);
      const tags = structureCell.transform.tags;
      const hidden = hiddenContentsOf(structureCell);
      const key = JSON.stringify(content.select);
      // an Entities row is the same by its id too
      const same = (h: HiddenContent) => JSON.stringify(h.select) === key || (!!h.id && h.id === content.id);
      const own = hidden.filter(same);
      const rest = hidden.filter((h) => !same(h));
      // a row's eye turned on shows all of it, whatever hid its atoms; a text, what it hid, else its atoms
      const shown = !content.id && own.length ? rest : revealed(ctx, node.id, content, rest);
      // hidden by a layer (`representation.hide`): its own show, in this step
      const layers = args.visible ? layerHiddenAtoms(ctx, node.id) : undefined;
      const veiled = !!layers && holdsAnyOf(ctx, node.id, content.select as Address, layers);
      const changes = args.visible
        ? shown.length !== hidden.length || shown.some((h, i) => h !== hidden[i])
        : !own.some((h) => !h.less);
      if (!changes && !veiled) return Unchanged(`It is already ${args.visible ? 'shown' : 'hidden'}`);
      if (veiled) await showLayers(ctx, node.id, content.select as Address, options.signal ?? signal);
      const select = content.select as Address;
      // a text's words may say something else later, or nothing: what it says now is what is hidden
      const now: HiddenContent =
        !args.visible && readsWords(select)
          ? { ...content, was: toExpression(compileTarget(engine, select, readerCompile(ctx, node.id))) }
          : content;
      const next = args.visible ? shown : [...rest, now];
      // the hidden list is the structure cell's flag, not a tag: a tag is a version, and a version on the structure
      // marks its whole subtree pending (plugin › Scene › Visibility)
      engine.state.data.updateCellState(node.id, { hiddenParts: next.map((h) => JSON.stringify(h)) });
      const b = engine.build();
      // an older session's tag goes once (the flag holds the list now)
      const legacy = tags?.filter((t) => t.startsWith(HiddenContentsTag)) ?? [];
      if (legacy.length) b.to(node.id).untag(legacy);
      await compileHidden(ctx, node.id, b);
      // the step in words (plugin › History, Step labels): "Hide <entity>", never the row's ref
      const what = contentWords(ctx, node, content, args.target);
      return {
        ...Changed(`${args.visible ? 'Shown' : 'Hidden'} in '${node.label}'`),
        label: `${args.visible ? 'Show' : 'Hide'} ${what}`,
        target: node.label,
      };
    },
  };

  // a component moved apart from its structure (plugin › Tools › Move: a ligand's own pose): its conformation
  // transform, the decorator between it and its representations (`setPlacement`)
  const transform: StructCommand<{ ref: Ref; matrix: Mat4 }> = {
    id: 'component.transform',
    needs: ['loaded-structure'],
    title: 'Transform component',
    category: 'Component',
    effect: 'commit',
    // a drag with a `gesture` is one step (F-MOVE-1)
    coalesce: 'component.transform',
    params: () => ({ ref: PD.Text(''), matrix: PD.Mat4(Mat4.identity()) }),
    async run(args) {
      const node = nodeOf(scene(), args.ref, ['component'], 'component');
      if (!(await setPlacement(engine, args.ref, args.matrix))) return Unchanged(`'${node.label}' is already there`);
      return Changed(`Moved '${node.label}'`);
    },
  };
  const resetTransform: StructCommand<{ ref: Ref }> = {
    id: 'component.reset-transform',
    needs: ['loaded-structure'],
    title: 'Reset component transform',
    category: 'Component',
    effect: 'commit',
    params: () => ({ ref: PD.Text('') }),
    async run(args) {
      const node = nodeOf(scene(), args.ref, ['component'], 'component');
      if (!(await setPlacement(engine, args.ref, 'loaded'))) return Unchanged(`'${node.label}' is not moved`);
      return Changed(`Reset '${node.label}'`);
    },
  };

  return [
    add,
    modify,
    rename,
    setVisibility,
    remove,
    list,
    contentsGet,
    contentsSetVisibility,
    transform,
    resetTransform,
  ];
}

/** What a hidden content is called: an Entities row's label (an entity's name, a chain's), else the target's words. */
function contentWords(
  ctx: StructFeatureContext,
  node: { readonly id: Ref; readonly label: string },
  content: HiddenContent,
  input: TargetInput,
): string {
  const scene = ctx.models.scene;
  if (content.id) {
    const data = scene.structureData(node.id);
    const n = scene.get(node.id);
    if (data && n) {
      const rows = entityRows(n, surveyStructure(data, ctx.config.targets.numbering));
      const row = [...rows.entities, ...[...rows.chains.values()].flat()].find((r) => r.id === content.id);
      if (row?.label) return row.label;
    }
  }
  return targetWords(input, nodeWords(scene));
}

/** `representation.show` of some atoms, joined to the run that asks: one step (plugin › Commands, Runner). */
async function showLayers(ctx: StructFeatureContext, structure: Ref, select: Address, signal: AbortSignal) {
  const target: Target = { structures: [structure], select };
  const r = await ctx.commands.group(
    'Show',
    async (scope) => {
      const run = scope.run as (id: string, args: object, o: object) => Promise<StructResult>;
      const o = await run('representation.show', { target }, { quiet: true });
      if (!o.ok) throw codedError(o.detail?.code ?? 'struct.layer.bad-value', o.message);
    },
    undefined,
    { signal },
  );
  if (!r.ok) throw codedError('struct.layer.bad-value', r.message);
}

/** The target tags of a cell (a modify replaces them). */
function targetTags(tags: readonly string[] | undefined): string[] {
  const keep = new Set(withoutTargetTag(tags));
  return (tags ?? []).filter((t) => !keep.has(t));
}

/**
 * What `contents.set-visibility` hides: an Entities row (`@<structure>/entities/<entity>[/<chain>[/<residue>]]`) as a
 * query of its atoms (plugin › Scene › Entities), or any target a component reads.
 */
function contentOf(ctx: StructFeatureContext, structure: Ref, input: TargetInput): HiddenContent {
  const prefix = `@${structure}/entities/`;
  if (typeof input === 'string' && input.startsWith(prefix)) {
    const select = entitiesRowSelect(input.slice(1));
    if (select) return { id: input.slice(1), select };
  }
  const target = readHeldTarget(ctx, input, structure);
  if ('node' in target.select) {
    throw codedError('struct.scene.not-found', `No entity or chain '${target.select.node}' in '${structure}'`);
  }
  return { select: target.select };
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

export const Component: StructFeature = {
  id: 'component',
  title: 'Components',
  depends: ['scene'],
  commands: componentCommands,
  init(ctx) {
    ctx.models.scene.readHidden((structure) => hiddenAtoms(ctx, structure));
    // a reaction, as the layers' (plugin › Themes › Layers): what a run changed under the components, in its step
    return ctx.runs.finish(() => followHidden(ctx));
  },
};
