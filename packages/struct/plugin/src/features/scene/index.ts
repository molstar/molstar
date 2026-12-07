/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `scene` feature: `plugin.models.scene` and `plugin.models.properties`, the eye of any node and of a structure's
// Components group, the scene in words; `scene.behavior.properties-on-load` (off) attaches properties on load;
// `scene.read-node`, a node's params for a view's form (`read-node.ts`).

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { BehaviorParams, StructBehavior } from '../../behaviors/types.js';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import { lazyCommands } from '../../commands/lazy.js';
import type { Granularity } from '../../selection/types.js';
import type { ScenePick, ScenePickArgs } from './pick.js';

export type { ScenePick, ScenePickArgs } from './pick.js';
export type { SceneNodeParams } from './read-node.js';
import { readNodeCommand, type SceneNodeParams } from './read-node.js';
import { InternalTagPrefix, StructSceneModel } from '../../models/scene.js';
import { Changed, cellOf, nodeOf, optional, setCellVisible, Unchanged } from '../../models/scene-edit.js';
import { StructPropertiesModel } from '../../models/scene-properties.js';
import type { Ref, SceneNode } from '../../models/scene-types.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { followDrawnVisibility } from './visibility.js';

declare module '../../commands/types.js' {
  interface StructModels {
    /** The scene derived from the engine's tree (plugin › Scene). */
    readonly scene: StructSceneModel;
    /** Custom properties per structure, attached on demand (plugin › Properties). */
    readonly properties: StructPropertiesModel;
  }
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /** Any scene node by ref (the rows' eye), or `<structure>/components` (the Components group's eye). */
    'scene.set-visibility': Cmd<{ node: Ref; visible: boolean }>;
    'scene.describe': Cmd<{ hidden?: boolean }, string>;
    /** What is under a point or along a ray, as a target and its label; `null` for nothing (or what is hidden). */
    'scene.pick': Cmd<ScenePickArgs, ScenePick | null>;
    /** A node's own params and their definition (a view's form); `null` for a node without params. */
    'scene.read-node': Cmd<{ node: Ref; committed?: boolean }, SceneNodeParams | null>;
  }
}

/** Node kinds whose eye is a cell's (lazy rows' eyes are `contents.set-visibility`'s). */
const CellKinds = [
  'structure',
  'component',
  'representation',
  'volume',
  'volume-representation',
  'shape',
  'particles',
  'particles-representation',
  'particles-cell',
  'measurement',
] as const;

/** The Components group's id under a structure: its eye's node. */
export const ComponentsGroup = '/components';

/** The tag an earlier Components eye kept on the structure (which components it hid): ignored, dropped when touched. */
const HiddenTag = `${InternalTagPrefix}components-hidden:`;

/**
 * The Components group's eye (F-SCENE-2): every component of the structure shown or hidden, as the components' own
 * eyes say (desired state, nothing remembered). A session that carries the old memory tag reads as the eyes say; the
 * tag goes the first time the command runs.
 */
async function setComponentsVisible(ctx: StructFeatureContext, structure: Ref, visible: boolean) {
  const { engine } = ctx;
  const node = nodeOf(ctx.models.scene, structure, ['structure'], 'structure');
  const stale = cellOf(engine, structure).transform.tags?.filter((t) => t.startsWith(HiddenTag)) ?? [];
  if (stale.length) {
    const b = engine.build();
    for (const tag of stale) b.to(structure).untag(tag);
    await b.commit();
  }
  const todo = ctx.models.scene
    .children(structure, 'components')
    .value.filter((c) => c.visible !== visible)
    .map((c) => c.id);
  if (todo.length === 0) {
    return Unchanged(`The components of '${node.label}' are already ${visible ? 'shown' : 'hidden'}`);
  }
  for (const ref of todo) setCellVisible(engine, ref, visible);
  return Changed(`${visible ? 'Shown' : 'Hidden'} the components of '${node.label}'`);
}

export function sceneCommands(ctx: StructFeatureContext): StructCommand[] {
  const { engine } = ctx;
  const setVisibility: StructCommand<{ node: string; visible: boolean }> = {
    id: 'scene.set-visibility',
    title: 'Set visibility',
    category: 'Scene',
    // `config.scene.visibilityUndoable`: hiding is an edit of the picture, or view state
    effect: ctx.config.scene.visibilityUndoable ? 'commit' : 'view',
    coalesce: 'scene.set-visibility',
    params: () => ({ node: PD.Text(''), visible: PD.Boolean(true) }),
    async run(args, { models }) {
      if (args.node.endsWith(ComponentsGroup)) {
        return setComponentsVisible(ctx, args.node.slice(0, -ComponentsGroup.length), args.visible);
      }
      const node = models.scene.get(args.node);
      const kind = node?.kind;
      const isCell = kind !== undefined && ((CellKinds as readonly string[]).includes(kind) || kind.startsWith('ext:'));
      if (!isCell) nodeOf(models.scene, args.node, [], 'scene node');
      const label = node!.label;
      if (!setCellVisible(engine, args.node, args.visible)) {
        return Unchanged(`'${label}' is already ${args.visible ? 'shown' : 'hidden'}`);
      }
      return Changed(`${args.visible ? 'Shown' : 'Hidden'} '${label}'`);
    },
  };
  const describe: StructCommand<{ hidden?: boolean }, string> = {
    id: 'scene.describe',
    title: 'Describe the scene',
    category: 'Scene',
    effect: 'read',
    safe: true,
    params: () => ({ hidden: optional(PD.Boolean(false)) }),
    async run(args, { models }) {
      const text = describeScene(models.scene, args.hidden ? hiddenCells(ctx) : undefined);
      return { data: text, message: text.split('\n')[0] };
    },
  };
  return [setVisibility, describe];
}

/** The scene in words (F-SCENE-9): one line a node, indented by depth; hidden plumbing cells listed on request. */
export function describeScene(scene: StructSceneModel, hidden?: readonly string[]): string {
  const roots = scene.roots.value;
  if (roots.length === 0 && !hidden?.length) return 'Nothing loaded.';
  const lines: string[] = [];
  const line = (n: SceneNode, depth: number) => {
    const marks = [n.visible ? '' : 'hidden', n.state === 'ok' ? '' : n.state].filter(Boolean).join(', ');
    lines.push(`${'  '.repeat(depth)}${n.kind} '${n.label}' (${n.id})${marks ? ` [${marks}]` : ''}`);
    for (const c of scene.children(n.id).value) line(c, depth + 1);
  };
  for (const r of roots) line(r, 0);
  if (hidden?.length) lines.push(`hidden cells: ${hidden.join(', ')}`);
  return lines.join('\n');
}

function hiddenCells(ctx: StructFeatureContext) {
  const out: string[] = [];
  const scene = ctx.models.scene;
  for (const [ref, cell] of ctx.engine.state.data.cells) {
    if (ref === ctx.engine.state.data.tree.root.ref || scene.get(ref)) continue;
    out.push(`${cell.transform.transformer.definition.display.name} (${ref})`);
  }
  return out;
}

declare module '../../behaviors/types.js' {
  interface StructBehaviorTable {
    /** Off: each structure made while it is on runs `structure.compute-properties` with `properties`. */
    'scene.behavior.properties-on-load': { properties: readonly string[] };
  }
}

/**
 * `scene.behavior.properties-on-load` (off): each structure a load made (the `loaded` event) gets `properties`
 * attached, through `structure.compute-properties` (a step of its own, queued behind the load's). An undo or a redo
 * brings structures back without a load, so it never runs then; nor while a history replay is restoring
 * (`history.restoring`: a run then would drop the redo list).
 */
export const PropertiesOnLoad: StructBehavior<BehaviorParams<'scene.behavior.properties-on-load'>> = {
  id: 'scene.behavior.properties-on-load',
  label: 'Compute properties on load',
  description: 'Attach these custom properties to each structure as it is loaded',
  params: { properties: PD.Value<readonly string[]>([]) },
  enabled: false,
  triggers: [{ event: 'loaded' }],
  register(ctx, params) {
    let properties = params.properties;
    ctx.event('loaded', (e) => {
      if (!properties.length || ctx.models.history.restoring) return;
      for (const structure of e.structures) void ctx.run('structure.compute-properties', { structure, properties });
    });
    return { update: (p) => (properties = p.properties), unregister: () => {} };
  },
};

export const Scene: StructFeature = {
  id: 'scene',
  title: 'Scene',
  models(ctx) {
    const scene = new StructSceneModel({ state: ctx.engine.state.data, data: ctx.engineData }, { config: ctx.config });
    // an eye's open transaction is the nodes' `visible` (plugin › Models › Overlay)
    scene.transactions = ctx.commands.transactions;
    const properties = new StructPropertiesModel(ctx.engine, scene);
    return { scene, properties };
  },
  commands: (ctx) => [
    ...sceneCommands(ctx),
    ...pickStub(ctx),
    readNodeCommand(ctx.engine, () => ctx.models.scene, ctx.commands.transactions, ctx.config),
  ],
  behaviors: [PropertiesOnLoad],
  init(ctx) {
    const { scene, properties } = ctx.models;
    const offs = [
      followDrawnVisibility(ctx.engine, ctx.engineData),
      ctx.settle.add(scene.settleSource),
      ctx.settle.add(properties.settleSource),
    ];
    // the models go with the feature (plugin › Lifecycle)
    return () => {
      for (const off of offs) off();
      properties.dispose();
      scene.dispose();
    };
  },
};

/** `scene.pick`: its stub here (the cheap checks), its code a chunk (`pick.ts`, plugin › Commands › Lazy). */
function pickStub(ctx: StructFeatureContext): StructCommand[] {
  const { engine, config } = ctx;
  type V3 = readonly [number, number, number];
  return lazyCommands(
    [
      {
        id: 'scene.pick',
        title: 'Pick',
        category: 'Scene',
        effect: 'read',
        safe: true,
        view: true,
        record: false,
        when: () => (engine.canvas3d ? true : { message: 'No view is attached', code: 'struct.view.none' }),
        params: () => ({
          view: optional(PD.Text(config.views.defaultId)),
          point: optional(PD.Value<readonly [number, number]>([0, 0])),
          ray: optional(PD.Value<{ origin: V3; direction: V3 }>({ origin: [0, 0, 0], direction: [0, 0, -1] })),
          granularity: optional(PD.Select<Granularity>('residue', PD.arrayToOptions([...PickLevels]))),
        }),
        check: (a) =>
          (a.point === undefined) !== (a.ray === undefined)
            ? undefined
            : a.point === undefined
              ? 'A point or a ray'
              : 'A point or a ray, not both',
      },
    ],
    () => import('./pick.js'),
    (m) => m.pickRuns(ctx),
  );
}

/** The levels a pick is made a target at. */
const PickLevels: readonly Granularity[] = [
  'element',
  'residue',
  'secondary-structure',
  'chain',
  'entity',
  'model',
  'structure',
  'operator',
  'element-instances',
  'residue-instances',
  'chain-instances',
];
