/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `scene` feature: `plugin.models.scene` and `plugin.models.properties`, the eye of any node and of a structure's
// Components group, the scene in words; `scene.behavior.properties-on-load` (off) attaches properties on load;
// `scene.read-node`, a node's params for a view's form (`read-node.ts`).

import { inCode, oneLine } from '@molstar/core/util/line-of-words';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { BehaviorParams, StructBehavior } from '../../behaviors/types.js';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import { lazyCommands } from '../../commands/lazy.js';
import type { Granularity } from '../../selection/types.js';
import type { ScenePick, ScenePickArgs } from './pick.js';

export type { PickedAtoms, PickedPart, ScenePick, ScenePickArgs } from './pick.js';
export type { SceneNodeParams } from './read-node.js';
import { readNodeCommand, type SceneNodeParams } from './read-node.js';
import { sceneDisplayLabels } from '../../models/scene-labels.js';
import { StructureInfo } from '@molstar/engine/behavior/dynamic/custom-props/structure-info';
import { PluginSpec } from '@molstar/engine/spec';
import { StructSceneModel } from '../../models/scene.js';
import type { SceneNumbers } from '../../models/scene-numbers.js';
import { Changed, nodeOf, optional, setCellVisible, Unchanged } from '../../models/scene-edit.js';
import { colorWord } from './color-value.js';
import { colorByWord, opacityWord, styleWord, visibleWord } from './picture-values.js';
import { StructPropertiesModel } from '../../models/scene-properties.js';
import type { Ref, SceneNode } from '../../models/scene-types.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { palettePlaces } from './palette-places.js';
import { followDrawnVisibility } from './visibility.js';

declare module '../../values/types.js' {
  interface StructValues {
    /** `#rrggbb` (what an `<input type="color">` has); takes a CSS name, `#rgb` or `0xrrggbb` too. */
    color: { value: string; takes: string | number };
    /** 0 (clear) to 1. */
    opacity: { value: number; takes: number };
    /** Whether it is shown: its own eye. */
    visible: { value: boolean; takes: boolean };
    /** What it is colored by, a color theme's name: `chain-id`, `element-symbol`, `uniform`. */
    colorBy: { value: string; takes: string };
    /** How it is drawn, a representation type's name: `cartoon`, `ball-and-stick`. */
    style: { value: string; takes: string };
  }
}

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
    /** What is under a point or along a ray (atoms, or a part of another node) and its label; `null` for nothing. */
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

/**
 * The Components group's eye (F-SCENE-2): every component of the structure shown or hidden, as the components' own
 * eyes say (desired state, nothing remembered). A session that carries the earlier memory (a
 * `struct:components-hidden:` tag on the structure) is read as the eyes say: the tag is ignored, never written, so the
 * run's effect stays what it says.
 */
async function setComponentsVisible(ctx: StructFeatureContext, structure: Ref, visible: boolean) {
  const { engine } = ctx;
  const node = nodeOf(ctx.models.scene, structure, ['structure'], 'structure');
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
  // (as the rows name them: two of one name are told apart)
  const names = sceneDisplayLabels(roots);
  const line = (n: SceneNode, depth: number) => {
    const marks = [n.visible ? '' : 'hidden', n.state === 'ok' ? '' : n.state].filter(Boolean).join(', ');
    const number = scene.numberOf(n.id);
    lines.push(
      `${'  '.repeat(depth)}${number === undefined ? '' : `#${number} `}${n.kind} ${inCode(oneLine(names.get(n.id) ?? n.label, 200))} (${n.id})${marks ? ` [${marks}]` : ''}`,
    );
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
  // which model, structure and chains of the scene each is: what their themes color by (plugin › Themes › Several structures)
  engine: { behaviors: [PluginSpec.Behavior(StructureInfo)] },
  models(ctx) {
    const scene = new StructSceneModel(
      { state: ctx.engine.state.data, data: ctx.engineData },
      { config: ctx.config, numbering: ctx.config.targets.numbering },
    );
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
  values: (ctx) => [colorWord(ctx), opacityWord(ctx), visibleWord(ctx, CellKinds), colorByWord(ctx), styleWord(ctx)],
  init(ctx) {
    const { scene, properties } = ctx.models;
    const offs = [
      followDrawnVisibility(ctx.engine, ctx.engineData),
      ctx.settle.add(scene.settleSource),
      // the structures' numbers go back with an undo and into a session (plugin › Scene › Numbers)
      ctx.checkpoint.add({
        id: 'structure-numbers',
        // they follow the tree, which says itself that it changed
        revision: () => 0,
        checkpoint: () => scene.numbers(),
        restore: (saved) => scene.restoreNumbers(saved as SceneNumbers),
        session: {
          kind: 'structure-numbers',
          item: 'number',
          param: 'number',
          include: 'scene',
          refs: true,
          items: () => Object.entries(scene.openNumbers()).map(([id, value]) => ({ id, value })),
          value: (items): SceneNumbers => ({
            of: Object.fromEntries(items.map((i) => [i.id, i.value as number | string])),
          }),
          absent: (): SceneNumbers => ({ of: {} }),
        },
      }),
      ctx.checkpoint.add(palettePlaces(ctx.engine)),
      ctx.settle.add(properties.settleSource),
      ...(ctx.targets.defaultLanguage === 'chimerax' ? [scene.useNumbers()] : []),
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
