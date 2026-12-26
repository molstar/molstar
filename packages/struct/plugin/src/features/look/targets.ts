/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the looks' commands reach from a target: its structures, and the representations it names (a node's, a
// component's of the same normalized target, or every one of a structure for `all`); colors read from text.

import { Color } from '@molstar/core/util/color';
import { ColorNames } from '@molstar/core/util/color/names';
import type { StructSceneModel } from '../../models/scene.js';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeatureContext } from '../../spec.js';
import { compileTarget, drawnTarget, readerCompile, targetStructures } from '../component/index.js';
import { componentKey, readTarget, type Target, type TargetInput } from '../component/target.js';

/** A target read: text through the target reader (keywords, `@node`, addresses, any composed language). */
export function targetOf(ctx: StructFeatureContext, input: TargetInput): Target {
  return readTarget(input, (t) => ctx.targets.readInput(t));
}

/** The structures a target applies to: a node's own structure, else the target's (or the current ones). */
export function structuresOf(scene: StructSceneModel, target: Target): readonly Ref[] {
  if ('node' in target.select) {
    const node = scene.get(target.select.node);
    if (!node) throw codedError('struct.scene.not-found', `No node '${target.select.node}'`);
    const structure = node.kind === 'structure' ? node.id : scene.structureOf(node.id);
    if (!structure) throw codedError('struct.scene.not-found', `No structure for '${target.select.node}'`);
    return [structure];
  }
  return targetStructures(scene, target);
}

/** Every representation of a structure, by its components. */
export function representationsUnder(scene: StructSceneModel, structure: Ref): Ref[] {
  const out: Ref[] = [];
  for (const c of scene.children(structure, 'components').value) {
    for (const r of scene.children(c.id).value) if (r.kind === 'representation') out.push(r.id);
  }
  return out;
}

/** The representations a target names, by structure (plugin › Themes: what `color-by` colors). */
export function representationsOf(ctx: StructFeatureContext, input: TargetInput): Map<Ref, Ref[]> {
  const scene = ctx.models.scene;
  const target = targetOf(ctx, input);
  const out = new Map<Ref, Ref[]>();
  if ('node' in target.select) {
    const node = scene.get(target.select.node)!;
    const [structure] = structuresOf(scene, target);
    if (node.kind === 'representation') out.set(structure, [node.id]);
    else if (node.kind === 'component')
      out.set(
        structure,
        scene
          .children(node.id)
          .value.filter((n) => n.kind === 'representation')
          .map((n) => n.id),
      );
    else out.set(structure, representationsUnder(scene, structure));
    return out;
  }
  const all = 'all' in target.select;
  for (const structure of structuresOf(scene, target)) {
    if (all) {
      out.set(structure, representationsUnder(scene, structure));
      continue;
    }
    const reprs: Ref[] = [];
    const compile = readerCompile(ctx, structure);
    const key = componentKey(compileTarget(ctx.engine, target.select, compile));
    for (const c of scene.children(structure, 'components').value) {
      const t = drawnTarget(ctx, c.id);
      if (!t || componentKey(compileTarget(ctx.engine, t.select, compile)) !== key) continue;
      for (const r of scene.children(c.id).value) if (r.kind === 'representation') reprs.push(r.id);
    }
    out.set(structure, reprs);
  }
  return out;
}

/** A color from a number, `#rrggbb`, `rgb(r, g, b)` or a CSS color name; undefined when it reads as none. */
export function readColor(input: unknown): Color | undefined {
  if (typeof input === 'number' && Number.isInteger(input) && input >= 0 && input <= 0xffffff) return Color(input);
  if (typeof input !== 'string') return undefined;
  const text = input.trim().toLowerCase();
  if (/^#[0-9a-f]{6}$/.test(text)) return Color.fromHexStyle(text);
  if (/^#[0-9a-f]{3}$/.test(text)) return Color.fromHexStyle(`#${[...text.slice(1)].map((c) => c + c).join('')}`);
  const rgb = /^rgb\(\s*(\d{1,3})\s*,\s*(\d{1,3})\s*,\s*(\d{1,3})\s*\)$/.exec(text);
  if (rgb) {
    const [r, g, b] = rgb.slice(1).map(Number);
    if (r <= 255 && g <= 255 && b <= 255) return Color.fromRgb(r, g, b);
    return undefined;
  }
  return Object.hasOwn(ColorNames, text) ? (ColorNames as Record<string, Color>)[text] : undefined;
}
