/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What some commands left in the scene, told from the scene as it was before them (plugin › Loading › What commands
// made): for who takes back what somebody else's code did and did not say.

import { type StateTransform, StateTree } from '@molstar/core/state';
import { immutableTree } from '../commands/checkpoint.js';
import type { Ref } from '../models/scene-types.js';
import type { StructPlugin, StructPluginInternals } from '../plugin-types.js';

const engineOf = (plugin: StructPlugin) => (plugin as StructPluginInternals).host.engine;

/** The scene as it is now, to be compared and gone back to. */
export interface SceneMark {
  readonly tree: StateTree;
}

export const markScene = (plugin: StructPlugin): SceneMark => ({ tree: immutableTree(engineOf(plugin)) });

export const isSameScene = (a: SceneMark, b: SceneMark): boolean => a.tree === b.tree;

/** Back to `mark`, the whole scene: for who knows that nobody else changed anything since. In a group. */
export async function returnToMark(plugin: StructPlugin, mark: SceneMark): Promise<void> {
  const engine = engineOf(plugin);
  await engine.runTask(engine.state.data.updateTree(mark.tree, { doNotLogTiming: true }));
}

export interface SceneChanges {
  /** The tops of what is new, each with nothing of before under it: removed, they leave the scene as it was. */
  readonly made: readonly Ref[];
  /** What was there before and is another now: its values, whether it is seen, what it lies in. */
  readonly changed: readonly CellChange[];
}

export interface CellChange {
  readonly was: StateTransform;
  /** None: it was removed. */
  readonly now?: StateTransform;
}

export function changesSince(before: SceneMark, after: SceneMark): SceneChanges {
  const was = before.tree.transforms;
  const { transforms, children } = after.tree;
  const changed: CellChange[] = [];
  StateTree.doPreOrder(before.tree, before.tree.root, undefined, (t) => {
    const now = transforms.has(t.ref) ? transforms.get(t.ref) : undefined;
    if (now !== t && (!now || now.parent !== t.parent || now.params !== t.params || !same(now.state, t.state)))
      changed.push(now ? { was: t, now } : { was: t });
  });
  /** Whether something of before is under it: a transform put between a structure and what is made of it. */
  const holdsOld = (ref: Ref): boolean => {
    for (const c of children.get(ref)?.values() ?? []) if (was.has(c) || holdsOld(c)) return true;
    return false;
  };
  const made: Ref[] = [];
  StateTree.doPreOrder(after.tree, after.tree.root, undefined, ({ ref, parent }) => {
    if (!was.has(ref) && was.has(parent) && !holdsOld(ref)) made.push(ref);
  });
  return { made, changed };
}

/**
 * Puts back what `changes` (the last first) left as it is still: what somebody changed since stays theirs. In a group.
 * Whether something stays that is not as it was: a value changed since on top of it, a cell removed or put elsewhere.
 */
export async function putBack(plugin: StructPlugin, changes: readonly CellChange[]): Promise<boolean> {
  const engine = engineOf(plugin);
  const tree = immutableTree(engine).asTransient();
  let isLeft = false;
  for (const { was, now } of changes) {
    const { ref } = was;
    // (gone since, and with it what was changed in it)
    if (now && !tree.transforms.has(ref)) continue;
    const at = now && tree.transforms.get(ref);
    if (!at || now.parent !== was.parent) {
      isLeft = true;
      continue;
    }
    if (now.params !== was.params) {
      if (at.params === now.params || same(at.params, now.params)) tree.setParams(ref, was.params);
      else if (!same(at.params, was.params)) isLeft = true;
    }
    // (each by itself: one hidden, and folded by a person since)
    const before = was.state as Readonly<Record<string, unknown>>;
    const left = now.state as Readonly<Record<string, unknown>>;
    const is = at.state as Readonly<Record<string, unknown>>;
    const back = Object.fromEntries(
      Object.keys({ ...before, ...left })
        .filter((k) => !same(left[k], before[k]) && same(is[k], left[k]))
        .map((k) => [k, before[k]]),
    );
    if (Object.keys(back).length) tree.assignState(ref, back);
  }
  await engine.runTask(engine.state.data.updateTree(tree, { doNotLogTiming: true }));
  return isLeft;
}

const same = (a: unknown, b: unknown) => a === b || JSON.stringify(a) === JSON.stringify(b);
