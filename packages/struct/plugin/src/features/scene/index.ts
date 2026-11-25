/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `scene` feature: `plugin.models.scene` and `plugin.models.properties`, the eye of any node, the scene in words.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { StructPropertiesModel } from '../../models/scene-properties.js';
import { StructSceneModel } from '../../models/scene.js';
import { Changed, nodeOf, setCellVisible, Unchanged } from '../../models/scene-edit.js';
import {
  optional,
  type SceneCommand,
  type SceneFeature,
  type SceneFeatureContext,
} from '../../models/scene-feature.js';
import type { SceneNode } from '../../models/scene-types.js';
import { followDrawnVisibility } from './visibility.js';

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

export function sceneCommands(ctx: SceneFeatureContext): SceneCommand[] {
  const { engine } = ctx;
  const setVisibility: SceneCommand<{ node: string; visible: boolean }> = {
    id: 'scene.set-visibility',
    title: 'Set visibility',
    category: 'Scene',
    // `config.scene.visibilityUndoable`: hiding is an edit of the picture, or view state
    effect: ctx.config.scene.visibilityUndoable ? 'commit' : 'view',
    coalesce: 'scene.set-visibility',
    params: () => ({ node: PD.Text(''), visible: PD.Boolean(true) }),
    async run(args, { models }) {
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
  const describe: SceneCommand<{ hidden?: boolean }, string> = {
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

function hiddenCells(ctx: SceneFeatureContext) {
  const out: string[] = [];
  const scene = ctx.models.scene;
  for (const [ref, cell] of ctx.engine.state.data.cells) {
    if (ref === ctx.engine.state.data.tree.root.ref || scene.get(ref)) continue;
    out.push(`${cell.transform.transformer.definition.display.name} (${ref})`);
  }
  return out;
}

export const Scene: SceneFeature = {
  id: 'scene',
  title: 'Scene',
  models(ctx) {
    const scene = new StructSceneModel({ state: ctx.engine.state.data, data: ctx.data }, { config: ctx.config });
    const properties = new StructPropertiesModel(ctx.engine, scene, ctx.config);
    return { scene, properties };
  },
  commands: sceneCommands,
  init(ctx) {
    const off = followDrawnVisibility(ctx.engine, ctx.data);
    return () => {
      off();
      ctx.models.properties.dispose();
      ctx.models.scene.dispose();
    };
  },
};
