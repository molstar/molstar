/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { PluginBehaviors } from '@molstar/plugin/behavior';
import { PluginConfig } from '@molstar/plugin/config';
import { PluginSpec } from '@molstar/plugin/spec';
import { Mmcif } from '@molstar/plugin/state/formats/trajectory/mmcif';
import { composeEngineSpec, createEngine } from '../spec.js';
import { load1cbs, MinimalParts } from './fixture.js';

const FocusLoci = PluginSpec.Behavior(PluginBehaviors.Representation.FocusLoci);
const HighlightLoci = PluginSpec.Behavior(PluginBehaviors.Representation.HighlightLoci);
const SelectLoci = PluginSpec.Behavior(PluginBehaviors.Representation.SelectLoci);
const LabelProvider = PluginSpec.Behavior(PluginBehaviors.Representation.DefaultLociLabelProvider);

describe('the engine spec', () => {
  it('concatenates the parts registry entries in order, an entry two parts list once', () => {
    const { spec } = composeEngineSpec([...MinimalParts, { id: 'again', engine: { registry: [Mmcif] } }]);
    expect(spec.registry).toEqual(MinimalParts[0].engine!.registry);
  });

  it('lists each dynamic behavior with the parts that list it, and only those', () => {
    const { spec, behaviors } = composeEngineSpec([
      { id: 'focus', engine: { behaviors: [FocusLoci] } },
      { id: 'labels', engine: { behaviors: [LabelProvider, FocusLoci] } },
      { id: 'data' },
    ]);
    expect(spec.behaviors).toEqual([FocusLoci, LabelProvider]);
    expect(behaviors).toEqual([
      { id: FocusLoci.transformer.id, by: ['focus', 'labels'] },
      { id: LabelProvider.transformer.id, by: ['labels'] },
    ]);
  });

  it("refuses a part listing the engine's highlight or select behavior, naming what does it instead", () => {
    for (const [behavior, names] of [
      [HighlightLoci, "hover feature's scheduler"],
      [SelectLoci, "selection's reaction"],
    ] as const) {
      let error: unknown;
      try {
        composeEngineSpec([...MinimalParts, { id: 'host-part', engine: { behaviors: [behavior] } }]);
      } catch (e) {
        error = e;
      }
      expect(error).toMatchObject({ code: 'struct.compose.engine-refused', data: { part: 'host-part' } });
      expect((error as Error).message).toContain(names);
    }
  });

  it('fails struct.compose.engine-conflict when two parts set a behavior or a config item differently', () => {
    const other = PluginSpec.Behavior(PluginBehaviors.Representation.FocusLoci, { bindings: {} as never });
    expect(() =>
      composeEngineSpec([
        { id: 'a', engine: { behaviors: [FocusLoci] } },
        { id: 'b', engine: { behaviors: [other] } },
      ]),
    ).toThrow(expect.objectContaining({ code: 'struct.compose.engine-conflict' }));
    expect(() =>
      composeEngineSpec([
        { id: 'a', engine: { config: [[PluginConfig.General.PixelScale, 1]] } },
        { id: 'b', engine: { config: [[PluginConfig.General.PixelScale, 2]] } },
      ]),
    ).toThrow(/Parts 'a' and 'b'/);
    const same = composeEngineSpec([
      { id: 'a', engine: { config: [[PluginConfig.General.PixelScale, 1]] } },
      { id: 'b', engine: { config: [[PluginConfig.General.PixelScale, 1]] } },
    ]);
    expect(same.spec.config).toEqual([[PluginConfig.General.PixelScale, 1]]);
  });

  it('gives finalize the last word', () => {
    const { spec } = composeEngineSpec(MinimalParts, { finalize: (s) => ({ ...s, behaviors: [FocusLoci] }) });
    expect(spec.behaviors).toEqual([FocusLoci]);
  });

  it('makes an engine with only the listed dynamic behaviors, the static built-ins always on', async () => {
    const { spec } = composeEngineSpec([...MinimalParts, { id: 'focus', engine: { behaviors: [FocusLoci] } }]);
    const engine = await createEngine(spec);
    const transformers = new Set([...engine.state.behaviors.cells.values()].map((c) => c.transform.transformer.id));
    expect(transformers.has(FocusLoci.transformer.id)).toBe(true);
    expect(transformers.has(HighlightLoci.transformer.id)).toBe(false);
    // the static ones are made by init(): the interactivity and label managers, the representation sync
    expect(engine.managers.interactivity).toBeDefined();
    expect(engine.managers.lociLabels).toBeDefined();
    const { cartoon } = await load1cbs(engine);
    expect(engine.state.data.cells.get(cartoon.ref)?.status).toBe('ok');
    engine.dispose();
  });

  it('rejects struct.engine.init-failed with the engine message as detail on a registry conflict', async () => {
    const clash = { formats: [{ ...Mmcif.formats![0] }] };
    const { spec } = composeEngineSpec([...MinimalParts, { id: 'clash', engine: { registry: [clash] } }]);
    const error = await createEngine(spec).catch((e) => e);
    expect(error.code).toBe('struct.engine.init-failed');
    expect(error.detail).toMatch(/mmcif/i);
  });
});
