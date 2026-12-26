/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */
// @vitest-environment node

import { StateTransformer } from '@molstar/core/state';
import { expect, it } from 'vitest';
import { sceneTestPlugin } from '../../models/_test/scene-fixture.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { kindOfTransformer, transformerOfKind } from '../kinds.js';
import { languageOf } from '../io.js';
import { sessionPartOf } from '../index.js';

// Every transformer the default composition carries is a kind of its sessions (plugin › Session › Data): what a feature
// or a format makes a cell with and lists nowhere would open as a placeholder. Runs isolated (`vitest.config.ts`): the
// process-wide registry holds the composition's alone.

/** No part of a saved scene: the root, a playing spin (a drawing, left out of saves); behaviors, by what they make. */
const NoCells = ['build-in.root', 'ms-plugin.create-behavior-category', 'ms-plugin.spin-structure-representation-3d'];
const isBehavior = (t: StateTransformer) => t.definition.to.some((o) => o.type?.typeClass === 'Behavior');

it('no transformer of the default composition is missing from its sessions, its late ones once loaded', async () => {
  const features = DefaultStructPluginSpec().features as StructFeature[];
  let ctx: StructFeatureContext | undefined;
  const spy: StructFeature = { id: 'test-context', title: 'Test', init: (c) => void (ctx = c) };
  const p = await sceneTestPlugin({ features: [...features, spy] });
  const missing = () => {
    const { transformers, openKinds } = languageOf(sessionPartOf(ctx!.config)!);
    return StateTransformer.getAll()
      .filter((t) => !isBehavior(t))
      .map((t) => t.id)
      .filter((id) => !NoCells.includes(id))
      .filter((id) => {
        const kind = kindOfTransformer(id);
        return !kind || !(transformers.has(kind) || openKinds.has(kind)) || transformerOfKind(kind) !== id;
      });
  };
  expect(missing()).toEqual([]);
  for (const f of features) await f.session?.late?.load(ctx!);
  expect(features.filter((f) => f.session?.late).length).toBeGreaterThan(0);
  expect(missing()).toEqual([]);
  await p.dispose();
});
