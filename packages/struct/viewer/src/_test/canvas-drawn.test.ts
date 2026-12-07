/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { DefaultCanvasEffects } from '@molstar/graphics/canvas3d/effects/default';
import { OcclusionProducer } from '@molstar/graphics/canvas3d/effects/occlusion';
import { DefaultPasses } from '@molstar/graphics/canvas3d/passes/default-passes';
import { MultiSamplePass } from '@molstar/graphics/canvas3d/passes/multi-sample';
import type { StructPlugin } from '@molstar/struct-plugin';
import { type StandInComposition, standInCanvasHost } from '@molstar/struct-plugin/testing-canvas';
import type { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { afterEach, describe, expect, it } from 'vitest';
import { CanvasCardModel } from '../views/looks/canvas-card-model.js';
import { SettingsViewModel } from '../views/settings/settings-model.js';
import { defaultPlugin } from './fixture.js';

// The canvas settings as the canvas draws them (viewer › Looks › Canvas settings, What the canvas draws), per row on the
// testing canvas composed as a page's or a host's is: what it does not compose hidden, what the device cannot draw
// disabled with why, the effects' order over the effects it lists, the display range in effect.

let plugin: StructPlugin | undefined;
const models: { dispose(): void }[] = [];
afterEach(async () => {
  for (const m of models.splice(0)) m.dispose();
  await plugin?.dispose();
  plugin = undefined;
});

async function on(composition?: StandInComposition) {
  plugin = await defaultPlugin();
  if (composition) await plugin.attachCanvas(standInCanvasHost(undefined, composition).host);
  await plugin.settle();
  const card = new CanvasCardModel(plugin);
  const settings = new SettingsViewModel(plugin);
  models.push(card, settings);
  return { plugin, card, settings };
}

const Everything: StandInComposition = { effects: DefaultCanvasEffects, passes: DefaultPasses };
/** A device whose context cannot run occlusion's or multi-sampling's programs, nor illumination. */
const Limited: StandInComposition = {
  ...Everything,
  graphics: {
    backend: 'webgl',
    unsupported: (code) => [...OcclusionProducer.programs, ...MultiSamplePass.programs].includes(code as never),
    illumination: 'no compute shaders',
  },
};

const lookParts = (card: CanvasCardModel) =>
  card.sections.filter((s) => !s.device).flatMap((s) => s.forms.map((f) => f.id));
const param = (form: ParamsFormModel, path: string) => {
  const [key, row] = path.split('/');
  const p = (form.params as PD.Params)[key];
  return row ? (p as PD.Group<PD.Params>).params[row] : p;
};
/** A device row in Settings' groups (and the card's device section): its param and why it is disabled. */
function deviceRow(models: { settings: SettingsViewModel; card: CanvasCardModel }, path: string) {
  const key = path.split('/')[0];
  const inSettings = models.settings.groups.find((g) => key in (g.form.params as object))!.form;
  const inCard = models.card.sections.at(-1)!.forms.find((f) => key in (f.form.params as object))!.form;
  return [inSettings, inCard].map((form) => ({
    hidden: !!param(form, path).isHidden,
    reason: form.disabledBy(path).value?.reason,
    description: param(form, path).description,
  }));
}

const Effects = ['occlusion', 'shadow', 'outline', 'depthOfField', 'bloom', 'glowLight', 'toneMapping'];
const PassRows = ['multiSample', 'volumeResolutionScale', 'illuminationBudget', 'illuminationPace'];
const EffectRows = ['sharpening', 'postprocessing/antialiasing'];

describe('what the canvas composes shows; what it does not is hidden', () => {
  it('a canvas composing every effect and pass: every row, the effects’ order', async () => {
    const m = await on(Everything);
    expect(lookParts(m.card)).toEqual(expect.arrayContaining([...Effects, 'illumination', 'effectOrder']));
    for (const path of [...PassRows, ...EffectRows])
      for (const row of deviceRow(m, path)) expect(row, path).toMatchObject({ hidden: false, reason: undefined });
  });

  it('a canvas composing nothing: no effect, no illumination, no order; the passes’ and effects’ device rows hidden', async () => {
    const m = await on({ effects: [], passes: {} });
    const parts = lookParts(m.card);
    for (const id of [...Effects, 'illumination', 'effectOrder']) expect(parts, id).not.toContain(id);
    expect(parts).toEqual(expect.arrayContaining(['background', 'lighting', 'fog', 'marking', 'camera', 'clipping']));
    for (const path of [...PassRows, ...EffectRows])
      for (const row of deviceRow(m, path)) expect(row.hidden, path).toBe(true);
  });

  it('no canvas: every row shows (nothing known to hide)', async () => {
    const m = await on();
    expect(lookParts(m.card)).toEqual(expect.arrayContaining([...Effects, 'illumination']));
    expect(lookParts(m.card)).not.toContain('effectOrder');
    for (const path of PassRows) for (const row of deviceRow(m, path)) expect(row.hidden, path).toBe(false);
  });

  it('followed: a canvas attached later makes the rows again; detached, every row shows again', async () => {
    const m = await on();
    await m.plugin.attachCanvas(standInCanvasHost(undefined, { effects: [], passes: {} }).host);
    await m.plugin.settle();
    expect(lookParts(m.card)).not.toContain('occlusion');
    expect(deviceRow(m, 'multiSample').map((r) => r.hidden)).toEqual([true, true]);
    m.plugin.detachCanvas();
    await m.plugin.settle();
    expect(lookParts(m.card)).toContain('occlusion');
    expect(deviceRow(m, 'multiSample').map((r) => r.hidden)).toEqual([false, false]);
  });
});

describe('what the device cannot draw is disabled, with why', () => {
  it("a look row, illumination's section and the device's rows: the reason the device gives", async () => {
    const m = await on(Limited);
    const occlusion = m.card.form('occlusion');
    expect(occlusion.disabledBy('occlusion').value?.reason).toBe('Not supported by the graphics backend (webgl).');
    expect(m.card.form('outline').disabledBy('outline').value).toBeUndefined();
    // illumination: its whole section (the pass's own check of the device)
    expect(m.card.form('illumination').disabledBy('enabled').value).toEqual({
      path: '',
      reason: 'Not supported by this device (no compute shaders).',
    });
    expect(deviceRow(m, 'multiSample').map((r) => r.reason)).toEqual([
      'Not supported by the graphics backend (webgl).',
      'Not supported by the graphics backend (webgl).',
    ]);
    for (const path of ['illuminationBudget', 'illuminationPace'])
      expect(deviceRow(m, path).map((r) => r.reason)).toEqual([
        'Not supported by this device (no compute shaders).',
        'Not supported by this device (no compute shaders).',
      ]);
    // what it can draw stays enabled
    expect(deviceRow(m, 'sharpening').map((r) => r.reason)).toEqual([undefined, undefined]);
  });
});

describe("the effects' order (a look section over the effects the canvas lists)", () => {
  it('a row per effect of the output chain, its own order by default; an edit is the look’s, undone', async () => {
    const m = await on(Everything);
    const order = m.card.form('effectOrder');
    expect(Object.keys(order.params)).toEqual(
      expect.arrayContaining(['dof', 'toneMapping', 'antialiasing', 'sharpening']),
    );
    expect(order.values.value.toneMapping).toBe((order.params as PD.Params).toneMapping.defaultValue);
    const steps = m.plugin.models.history.steps.value.length;
    order.set('sharpening', -40);
    await m.plugin.settle();
    expect(m.plugin.models.canvas.look().value.effectOrder).toMatchObject({ sharpening: -40 });
    expect(m.plugin.models.history.steps.value.length).toBe(steps + 1);
    await m.plugin.commands.run('history.undo', {});
    await m.plugin.settle();
    expect(order.values.value.sharpening).toBe((order.params as PD.Params).sharpening.defaultValue);
  });
});

describe('the display range says what is in effect', () => {
  it('its description ends with the status, said again as the device asks another range', async () => {
    const m = await on({ effects: [] });
    for (const row of deviceRow(m, 'displayRange')) expect(row.description).toMatch(/\(HDR: off\)$/);
    await m.plugin.commands.run('settings.set', { area: 'device', values: { displayRange: 'auto' } });
    await m.plugin.settle();
    for (const row of deviceRow(m, 'displayRange'))
      expect(row.description).toMatch(/\(HDR: not available \(this screen is not HDR\)\)$/);
  });
});
