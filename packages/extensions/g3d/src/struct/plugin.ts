/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// G3D's Struct* plugin part, loaded (the package's `_spec`, Plugin part): the engine hook registers v5's reader (its
// visuals: a component per haplotype), its "Load Genome 3D (G3D)" action and the query symbols (haplotype,
// chromosome, region), all undone with the part; the hover line is v5's genomic position. Imported only by the stub's
// `load`.

import { objectForEach } from '@molstar/core/util/object';
import { stringToWords } from '@molstar/core/util/string';
import { DefaultQueryRuntimeTable } from '@molstar/model/script/runtime/query/base';
import type { StructExtension, LabelProvider } from '@molstar/struct-plugin';
import { ensureLookNames } from '@molstar/struct-plugin/extension';
import { G3DHeaderFromUrl, G3dProvider, LoadG3D } from '../format.js';
import { G3dInfoDataProperty, G3dLabelProvider, G3dSymbols, g3dHaplotypeQuery } from '../model.js';
import { G3dFormatInfo, G3dId, G3dLabelId } from './types.js';

/** v5's line ("Start: 1200000 | resolution 200000") for a sphere of a G3D model. */
export const G3dLabel: LabelProvider = {
  id: G3dLabelId,
  priority: 5,
  line(_t, ctx) {
    const loci = ctx.loci();
    const text = loci && G3dLabelProvider.label(loci);
    return text ? { text, format: 'html' } : undefined;
  },
};

type Engine = Parameters<NonNullable<typeof G3dProvider.visuals>>[0];
type Parsed = Parameters<NonNullable<typeof G3dProvider.visuals>>[1];

/**
 * v5's visuals (`G3dProvider`'s): the model, its structure, and per haplotype its spheres as a cartoon colored by
 * polymer instance, size 0.25; each haplotype a component (Struct*'s kind: a component node, named by its haplotype,
 * where v5's is a selection), so the scene lists it with its representation.
 */
async function visuals(plugin: Engine, data: Parsed) {
  const builder = plugin.builders.structure;
  const model = await builder.createModel(data.trajectory);
  if (!model) return;
  const structure = await builder.createStructure(model);
  const info = G3dInfoDataProperty.get(model.data!);
  if (!info) return;
  for (const h of info.haplotypes) {
    const component = await builder.tryCreateComponentFromExpression(structure, g3dHaplotypeQuery(h), `g3d-${h}`, {
      label: stringToWords(h),
    });
    if (!component) continue;
    await builder.representation.addRepresentation(component, {
      type: 'cartoon',
      color: 'polymer-index',
      size: 'uniform',
      sizeParams: { value: 0.25 },
    });
  }
}

/** v5's reader with Struct*'s components (`visuals`). */
const Reader: typeof G3dProvider = { ...G3dProvider, visuals };

/** G3D, loaded: what the stub (`G3d`) declares. */
export const G3dLoaded: StructExtension = {
  id: G3dId,
  title: 'G3D (genome models)',
  formats: [G3dFormatInfo],
  engineHook({ registrar }) {
    registrar.registryEntry({ formats: [Reader], actions: [LoadG3D] });
    objectForEach(G3dSymbols, (s) => DefaultQueryRuntimeTable.addSymbol(s));
    registrar.add(() => objectForEach(G3dSymbols, (s) => DefaultQueryRuntimeTable.removeSymbol(s)));
  },
  // the action's cell; the file's are its reader's
  session: { transformers: [G3DHeaderFromUrl as never] },
  // the names v5's visuals draw with, registered through the look before a file is read (plugin › Themes › On demand)
  init: async (ctx) => {
    await ensureLookNames(ctx.config, {
      representations: ['cartoon'],
      colorThemes: ['polymer-index'],
      sizeThemes: ['uniform'],
    });
    return undefined;
  },
  labels: [G3dLabel],
};
