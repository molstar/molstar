/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import type { PluginContext } from '@molstar/plugin/context';
import { BallAndStick } from '@molstar/plugin/registry/structure/ball-and-stick';
import { Cartoon } from '@molstar/plugin/registry/structure/cartoon';
import { DefaultHierarchyPresetEntry } from '@molstar/plugin/state/builder/structure/hierarchy-presets/default';
import { AtomicDetailPresetEntry } from '@molstar/plugin/state/builder/structure/representation-presets/atomic-detail';
import { PolymerCartoonPresetEntry } from '@molstar/plugin/state/builder/structure/representation-presets/polymer-cartoon';
import { Mmcif } from '@molstar/plugin/state/formats/trajectory/mmcif';
import type { EnginePart } from '../spec.js';

/** What the engine tests compose: mmCIF, the cartoon and ball-and-stick, the default presets; no dynamic behaviors. */
export const MinimalParts: readonly EnginePart[] = [
  {
    id: 'structure',
    engine: {
      registry: [
        Mmcif,
        Cartoon,
        BallAndStick,
        DefaultHierarchyPresetEntry,
        PolymerCartoonPresetEntry,
        AtomicDetailPresetEntry,
      ],
    },
  },
];

let cif: string | undefined;
export function cif1cbs() {
  cif ??= readFileSync(new URL('../../../../../../data/examples/1cbs_updated.cif', import.meta.url), 'utf8');
  return cif;
}

/** 1CBS loaded and its polymer drawn as a cartoon, by the engine's builders (each an update of its own). */
export async function load1cbs(engine: PluginContext) {
  const data = await engine.builders.data.rawData({ data: cif1cbs(), label: '1cbs' });
  const trajectory = await engine.builders.structure.parseTrajectory(data, 'mmcif');
  const model = await engine.builders.structure.createModel(trajectory);
  const structure = await engine.builders.structure.createStructure(model);
  const polymer = await engine.builders.structure.tryCreateComponentStatic(structure, 'polymer');
  if (!polymer) throw new Error('no polymer component');
  const cartoon = await engine.builders.structure.representation.addRepresentation(polymer, { type: 'cartoon' });
  return { structure, cartoon };
}
