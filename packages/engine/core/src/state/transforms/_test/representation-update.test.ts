/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// What an update of a structure representation does again, as an animation frame updates it: a frame of an MVS
// story changes a representation's own params (opacity, emissive, clipping), a trajectory frame its structure.

import { describe, expect, it, vi } from 'vitest';
import { PluginContext } from '@molstar/engine/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { StructureRepresentation3D } from '@molstar/engine/state/transforms/structure/representation';
import { ModelFromTrajectory } from '@molstar/engine/state/transforms/structure/hierarchy';
import { CustomPropertyDescriptor } from '@molstar/model/model/custom-property';
import { RuntimeContext } from '@molstar/core/task';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CustomModelProperty } from '@molstar/model/props/common/custom-model-property';
import { SecondaryStructureProvider } from '@molstar/model/props/computed/secondary-structure';
import { pdbEnsemble } from '../../animation/_test/harness.js';

async function representation() {
  const plugin = new PluginContext(DefaultPluginSpec());
  await plugin.init();
  const data = await plugin.builders.data.rawData({ data: pdbEnsemble(2, 6), label: 'ensemble' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = await plugin.builders.structure.createStructure(model);
  const repr = await plugin.builders.structure.representation.addRepresentation(structure, {
    type: 'ball-and-stick',
    color: 'chain-id',
  });
  const colorThemes = plugin.representation.structure.themes.colorThemeRegistry;
  const create = vi.spyOn(colorThemes, 'create');
  const update = (f: (old: any) => any) => plugin.build().to(repr).update(StructureRepresentation3D, f).commit();
  return { plugin, model, repr, create, update };
}

describe('a structure representation update', () => {
  it('keeps its themes when only its own params change', async () => {
    const { plugin, repr, create, update } = await representation();
    await update((old) => ({ ...old, type: { ...old.type, params: { ...old.type.params, alpha: 0.5 } } }));
    expect(create).not.toHaveBeenCalled();
    const obj = plugin.state.data.cells.get(repr.ref)!.obj!;
    expect(obj.data.repr.props.alpha).toBe(0.5);
  });

  it('makes the themes again when it is evaluated with its params as they were (an ancestor changed)', async () => {
    // e.g. the secondary structure type of the structure's properties: a theme holds the version of what it reads
    const { create, update } = await representation();
    // (equal params, other objects: a shallow-equal update is dropped by the builder)
    await update((old) => ({ ...old, type: { ...old.type, params: { ...old.type.params } } }));
    expect(create).toHaveBeenCalledTimes(1);
  });

  it('makes the themes again when a property of the structure was computed again in the same update', async () => {
    // e.g. one snapshot frame that changes the secondary structure type of the structure's properties and the alpha
    const { plugin, repr, create, update } = await representation();
    const structure = plugin.state.data.cells.get(repr.ref)!.obj!.data.sourceData;
    await SecondaryStructureProvider.attach(
      { runtime: RuntimeContext.Synchronous, assetManager: plugin.managers.asset },
      structure,
      { type: { name: 'dssp', params: {} } } as any,
      true,
    );
    create.mockClear();
    await update((old) => ({ ...old, type: { ...old.type, params: { ...old.type.params, alpha: 0.5 } } }));
    expect(create).toHaveBeenCalledTimes(1);
  });

  it('makes the themes again when a value of the model in its file was read again in the same update', async () => {
    const provider = CustomModelProperty.createProvider({
      label: 'Test',
      descriptor: CustomPropertyDescriptor({ name: 'test-per-model' }),
      type: 'per-model',
      defaultParams: { of: PD.Numeric(0) },
      getParams: () => ({ of: PD.Numeric(0) }),
      isApplicable: () => true,
      obtain: async () => ({ value: 1 }),
    });
    const { plugin, repr, create, update } = await representation();
    const { model } = plugin.state.data.cells.get(repr.ref)!.obj!.data.sourceData;
    for (const [alpha, read] of [
      [0.5, true],
      [0.6, false],
      [0.7, true],
    ] as const) {
      create.mockClear();
      const context = { runtime: RuntimeContext.Synchronous, assetManager: plugin.managers.asset };
      if (read) await provider.attach(context, model, { of: alpha });
      await update((old) => ({ ...old, type: { ...old.type, params: { ...old.type.params, alpha } } }));
      expect(create).toHaveBeenCalledTimes(read ? 1 : 0);
    }
  });

  it('makes the themes again when their params change', async () => {
    const { create, update } = await representation();
    await update((old) => ({ ...old, colorTheme: { name: 'element-symbol', params: {} } }));
    expect(create).toHaveBeenCalledTimes(1);
  });

  it('makes the themes again on a new structure', async () => {
    const { plugin, model, create } = await representation();
    await plugin
      .build()
      .to(model)
      .update(ModelFromTrajectory, () => ({ modelIndex: 1 }))
      .commit();
    expect(create).toHaveBeenCalledTimes(1);
  });
});
