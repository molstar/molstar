/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The session's tests: the minimal spec with the session and snapshots features, the session tree of a saved file.

import type { Node } from '@molstar/core/repr/tree';
import type { StructPluginConfigPatch } from '../../config.js';
import { Snapshots } from '../../features/snapshots/index.js';
import { type SceneTestPlugin, sceneFeatures, sceneTestPlugin } from '../../models/_test/scene-fixture.js';
import type { StructFeature } from '../../spec.js';
import { DefaultStructPluginConfig } from '../../config.js';
import { Session } from '../index.js';
import { readSession } from '../io.js';

export function sessionFeatures(base: readonly StructFeature[] = sceneFeatures()): StructFeature[] {
  // once the specs list them, they are there already
  return [...base, ...[Session, Snapshots].filter((f) => !base.some((b) => b.id === f.id))];
}

export function sessionTestPlugin(
  options: { features?: readonly StructFeature[]; config?: StructPluginConfigPatch } = {},
): Promise<SceneTestPlugin> {
  return sceneTestPlugin({
    features: options.features ?? sessionFeatures(),
    ...(options.config ? { config: options.config } : {}),
  });
}

/** A saved file's session tree. */
export async function treeOf(bytes: Uint8Array): Promise<Node> {
  const r = await readSession(bytes, DefaultStructPluginConfig());
  if ('refused' in r) throw r.refused;
  return r.root;
}
