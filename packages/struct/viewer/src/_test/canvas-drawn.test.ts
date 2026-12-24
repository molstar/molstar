/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PDValue, type ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { nameToLabel } from '@molstar/ui/text/labels';
import { LookEffectIds } from '@molstar/struct-plugin/features/canvas/look';
import { canvasLookParams, EffectNames, effectName } from '@molstar/struct-plugin/features/canvas/look-params';
import { DefaultCanvasEffects } from '@molstar/graphics/canvas3d/effects/default';
import { OcclusionProducer } from '@molstar/graphics/canvas3d/effects/occlusion';
import { DefaultPasses } from '@molstar/graphics/canvas3d/passes/default-passes';
import { MultiSamplePass } from '@molstar/graphics/canvas3d/passes/multi-sample';
import type { StructPlugin } from '@molstar/struct-plugin';
import { type StandInComposition, standInCanvasHost } from '@molstar/struct-plugin/testing-canvas';
import type { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { DeviceParams } from '@molstar/struct-plugin/features/canvas/device';
import type { CanvasDrawn } from '@molstar/struct-plugin/features/canvas/model';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { deviceParamsOf } from '../views/looks/canvas-drawn.js';
import { CanvasCardModel } from '../views/looks/canvas-card-model.js';
import { movedOrder } from '../views/looks/effect-order.js';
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
  }));
}

const Effects = ['occlusion', 'shadow', 'outline', 'depthOfField', 'bloom', 'glowLight', 'toneMapping'];
const PassRows = ['multiSample', 'volumeResolutionScale', 'illuminationBudget', 'illuminationPace'];
const EffectRows = ['sharpening', 'postprocessing/antialiasing'];

describe('what the canvas composes shows; what it does not is hidden', () => {
  it('a canvas composing every effect and pass: every row, the effects’ order', async () => {
    const m = await on(Everything);
    expect(lookParts(m.card)).toEqual(expect.arrayContaining([...Effects, 'illumination', 'effectOrder']));
    // every row drawn; the device gives no reason (Illumination's budget and pace wait on its switch: below)
    for (const path of [...PassRows, ...EffectRows])
      for (const row of deviceRow(m, path)) {
        expect(row.hidden, path).toBe(false);
        if (!path.startsWith('illumination')) expect(row.reason, path).toBeUndefined();
      }
  });

  it('a canvas composing nothing: no effect, no illumination, no order; the passes’ and effects’ device rows hidden', async () => {
    const m = await on({ effects: [], passes: {} });
    const parts = lookParts(m.card);
    for (const id of [...Effects, 'illumination', 'effectOrder']) expect(parts, id).not.toContain(id);
    expect(parts).toEqual(expect.arrayContaining(['background', 'lighting', 'fog', 'marking', 'camera', 'clipping']));
    for (const path of [...PassRows, ...EffectRows])
      for (const row of deviceRow(m, path)) expect(row.hidden, path).toBe(true);
  });

  it('the backend row offers what the composition lists, and is not there with one choice', () => {
    const row = (backends: CanvasDrawn['backends']) =>
      deviceParamsOf(
        { backend: DeviceParams.backend },
        { effects: [], passes: [], unsupported: {}, displayRange: '', backends },
      ).backend as PD.Select<string>;
    expect(row(['auto', 'webgl2', 'webgl1']).options.map(([id]) => id)).toEqual(['auto', 'webgl2', 'webgl1']);
    expect(row(['auto', 'webgl2', 'webgl1']).isHidden).toBeFalsy();
    expect(row(['auto', 'webgpu']).isHidden).toBe(true);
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
    // illumination: its switch row (the pass's own check of the device), its rows behind it
    expect(m.card.form('illumination').disabledBy('illumination/steps').value).toEqual({
      path: 'illumination',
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

describe('illumination: one switch row, its rows behind it', () => {
  const reason = 'Turn on Illumination to change this.';
  const enabled = (form: ParamsFormModel) => (form.values.value as { illumination: { enabled: boolean } }).illumination;

  it('one row, the engine group switched by its enabled; its rows give no reason while off (they are not drawn)', async () => {
    const m = await on(Everything);
    const form = m.card.form('illumination');
    expect(Object.keys(form.params as object)).toEqual(['illumination']);
    expect((param(form, 'illumination') as PD.Group<PD.Params>).switchedBy).toBe('enabled');
    expect(enabled(form).enabled).toBe(false);
    for (const key of ['illumination', 'illumination/steps', 'illumination/denoise', 'illumination/shadowSoftness'])
      expect(form.disabledBy(key).value, key).toBeUndefined();
    // the switch: the look's `illumination.on`, its params unchanged
    const params = { ...m.plugin.models.canvas.look().value.illumination.params };
    form.set('illumination', { ...enabled(form), enabled: true });
    await m.plugin.settle();
    expect(m.plugin.models.canvas.look().value.illumination).toEqual({ on: true, params });
  });

  it('its device rows, the budget and pace, follow the switch in the card and in Settings', async () => {
    const m = await on(Everything);
    const rows = ['illuminationBudget', 'illuminationPace'];
    const form = m.card.form('illumination');
    expect(deviceRow(m, rows[0]).map((r) => r.reason)).toEqual([reason, reason]);
    expect(deviceRow(m, rows[1]).map((r) => r.reason)).toEqual([reason, reason]);
    // the rows around them are not Illumination's
    expect(deviceRow(m, 'sharpening').map((r) => r.reason)).toEqual([undefined, undefined]);
    form.set('illumination', { ...enabled(form), enabled: true });
    await m.plugin.settle();
    for (const row of rows)
      expect(
        deviceRow(m, row).map((r) => r.reason),
        row,
      ).toEqual([undefined, undefined]);
    form.set('illumination', { ...enabled(form), enabled: false });
    await m.plugin.settle();
    expect(deviceRow(m, rows[0]).map((r) => r.reason)).toEqual([reason, reason]);
  });

  it("where the device cannot draw it, the device's reason disables the switch row and the budget", async () => {
    const m = await on(Limited);
    const form = m.card.form('illumination');
    expect(enabled(form).enabled).toBe(false);
    const device = 'Not supported by this device (no compute shaders).';
    expect(form.disabledBy('illumination').value).toEqual({ path: 'illumination', reason: device });
    for (const row of ['illuminationBudget', 'illuminationPace'])
      expect(
        deviceRow(m, row).map((r) => r.reason),
        row,
      ).toEqual([device, device]);
  });
});

describe("the effects' order (one row opening a list of the effects the canvas lists)", () => {
  it('the chain’s effects in the order they run, the canvas’s own by default; a move is the look’s, one step, undone', async () => {
    const m = await on(Everything);
    const order = m.card.order;
    const ids = () => order.items.value.map((i) => i.id);
    expect(ids()).toEqual(expect.arrayContaining(['dof', 'toneMapping', 'antialiasing', 'sharpening']));
    const ranks = order.items.value.map((i) => i.rank);
    expect([...ranks].sort((a, b) => a - b)).toEqual(ranks);
    const before = ids();
    const items = order.items.value;
    const steps = m.plugin.models.history.steps.value.length;
    // the first to run moved last: every effect gets a number of its own, by the place it lands in
    expect(await order.move(0, before.length - 1)).toBe(true);
    await m.plugin.settle();
    expect(ids()).toEqual([...before.slice(1), before[0]]);
    expect(m.plugin.models.canvas.look().value.effectOrder).toEqual(movedOrder(items, 0, before.length - 1));
    expect(Object.keys(m.plugin.models.canvas.look().value.effectOrder ?? {}).sort()).toEqual([...before].sort());
    expect(m.plugin.models.history.steps.value.length).toBe(steps + 1);
    await m.plugin.commands.run('history.undo', {});
    await m.plugin.settle();
    expect(ids()).toEqual(before);
    // in place, or outside the list: nothing
    expect(await order.move(1, 1)).toBe(false);
    expect(await order.move(0, before.length)).toBe(false);
  });

  it('one row, Effect order, its description the rule; no row per effect (the sliders are gone)', async () => {
    const m = await on(Everything);
    const part = m.card.sections.flatMap((s) => s.forms).find((f) => f.id === 'effectOrder')!;
    expect(part.order).toBe(m.card.order);
    const params = part.form.params as PD.Params;
    expect(Object.keys(params)).toEqual(['effectOrder']);
    expect(params.effectOrder.label).toBe('Effect order');
    expect(params.effectOrder.description).toMatch(/^The order the effects run in, first at the top/);
  });

  it('two quick moves before the first commits: the second builds on the first, both kept, two steps', async () => {
    const m = await on(Everything);
    const order = m.card.order;
    const ids = () => order.items.value.map((i) => i.id);
    const [a, b, c, ...rest] = ids();
    const steps = m.plugin.models.history.steps.value.length;
    // the first's run is not settled when the second starts (two keys at once)
    const first = order.move(0, 1);
    expect(ids().slice(0, 3)).toEqual([b, a, c]);
    const second = order.move(1, 2);
    expect(await Promise.all([first, second])).toEqual([true, true]);
    await m.plugin.settle();
    expect(ids()).toEqual([b, c, a, ...rest]);
    expect(m.plugin.models.history.steps.value.length).toBe(steps + 2);
  });

  it('an undo while a move is on its way drops the order as moved: the next move never sends the undone one', async () => {
    const m = await on(Everything);
    const order = m.card.order;
    const ids = () => order.items.value.map((i) => i.id);
    const [a, b, c, ...rest] = ids();
    // the move's run committed but not yet answered (its promise held)
    const run = m.plugin.commands.run.bind(m.plugin.commands);
    let release!: () => void;
    const held = new Promise<void>((r) => {
      release = r;
    });
    const spy = vi.spyOn(m.plugin.commands, 'run').mockImplementation(((id: string, args: object, o?: object) =>
      id === 'canvas.set'
        ? run(id as never, args as never, o as never).then(async (r) => {
            await held;
            return r;
          })
        : run(id as never, args as never, o as never)) as never);
    try {
      const first = order.move(0, 1);
      await m.plugin.settle();
      expect(ids().slice(0, 3)).toEqual([b, a, c]);
      await m.plugin.commands.run('history.undo', {});
      await m.plugin.settle();
      // the look's again: the order as moved stood on the look the undo took back
      expect(ids()).toEqual([a, b, c, ...rest]);
      const second = order.move(0, 2);
      release();
      await Promise.all([first, second]);
      await m.plugin.settle();
      expect(ids()).toEqual([b, c, a, ...rest]);
    } finally {
      release();
      spy.mockRestore();
    }
  });

  it('ties are spread before a move: each effect a number of its own', () => {
    const items = ['a', 'b', 'c'].map((id) => ({ id, label: id, rank: 5 }));
    expect(movedOrder(items, 2, 0)).toEqual({ c: 5, a: 15, b: 25 });
    // distinct: each takes the number of the place it lands in
    const ranked = ['a', 'b', 'c'].map((id, i) => ({ id, label: id, rank: i - 1 }));
    expect(movedOrder(ranked, 0, 2)).toEqual({ b: -1, c: 0, a: 1 });
  });
});

describe("the effects' order's names", () => {
  it('each effect is named as its section reads, never the id in words', async () => {
    const m = await on(Everything);
    const names = Object.fromEntries(m.card.order.items.value.map((i) => [i.id, i.label]));
    expect(names.dof).toBe('Depth of field');
    expect(names.toneMapping).toBe('Tone mapping');
    expect(names.antialiasing).toBe('Antialiasing');
    expect(names.sharpening).toBe('Sharpening');
    expect(effectName('myGlowFx')).toBe('My glow fx');
  });

  it('an effect no one named here (an extension’s) is its id as a sentence-case label, not the engine’s title case', () => {
    const order = PDValue.Group({
      myGlowFx: PDValue.Numeric(0, {}, { label: 'My Glow Fx' }),
    });
    const params = canvasLookParams(order).effectOrder as PD.Params;
    expect(params.myGlowFx.label).toBe('My glow fx');
  });

  it('the card’s effect sections are titled by the same names', async () => {
    const m = await on(Everything);
    const titles = Object.fromEntries(m.card.sections.flatMap((s) => s.forms.map((f) => [f.id, f.title])));
    for (const [section, id] of Object.entries(LookEffectIds)) expect(titles[section], section).toBe(EffectNames[id]);
  });
});

/** Proper names in a label, written as such (people's, techniques'). */
const ProperNames: ReadonlySet<string> = new Set(['Blinn', 'Phong', 'Lambert', 'Beer', 'Fresnel', 'Gaussian']);

describe('the canvas settings read in sentence case', () => {
  it('no row of a look section is labelled in title case (the engine labels over)', async () => {
    const m = await on(Everything);
    const labels: string[] = [];
    const walk = (params: PD.Params) => {
      for (const p of Object.values(params) as PD.Any[]) {
        if (p.label) labels.push(p.label);
        if (p.type === 'group') walk(p.params);
        if (p.type === 'mapped')
          for (const g of Object.values(p.map ?? {})) walk((g as PD.Group<PD.Params>).params ?? {});
      }
    };
    for (const s of m.card.sections.filter((s) => !s.device)) {
      labels.push(s.title);
      for (const f of s.forms) {
        labels.push(f.title);
        walk(f.form.params as PD.Params);
      }
    }
    expect(labels).toEqual(expect.arrayContaining(['Glow light', 'Tone mapping', 'Field of view']));
    // a word after the first in capitals-then-lower case is a title-cased common word, unless the label rule spells it
    // that way (an initialism, a spelled name) or it is a proper name
    const spelled = (w: string) => {
      const lower = w.toLowerCase();
      return nameToLabel(lower) !== lower[0].toUpperCase() + lower.slice(1);
    };
    const titled = (l: string) =>
      l
        .split(/\s+/)
        .slice(1)
        .filter((w) => /^\p{Lu}\p{Ll}/u.test(w) && !spelled(w) && !ProperNames.has(w));
    expect(labels.filter((l) => titled(l).length)).toEqual([]);
    // the rule itself: it flags a title-cased common word
    expect(titled('Glow Light')).toEqual(['Light']);
  });
});

describe('the display range says what is in effect', () => {
  it("its row's help ends with the status, followed in place: no form made again, a held row kept", async () => {
    const m = await on({ effects: [] });
    const group = () => m.settings.groups.find((g) => 'displayRange' in (g.form.params as object))!;
    const before = group();
    const param = (before.form.params as PD.Params).displayRange;
    const help = m.settings.help('displayRange', param)!(before.form.values)!;
    expect(help.value?.description).toMatch(/\(HDR: off\)$/);
    // a row of the same form held mid-edit (a slider's press) while the range changes
    const groups = m.settings.groups;
    const pick = before.form.params as PD.Params;
    const held = Object.keys(pick).find((k) => pick[k].type === 'number')!;
    before.form.begin(held);
    before.form.setAt(held, (pick[held] as PD.Numeric).min ?? 0);
    await m.plugin.commands.run('settings.set', { area: 'device', values: { displayRange: 'auto' } });
    await m.plugin.settle();
    expect(help.value?.description).toMatch(/\(HDR: not available \(this screen is not HDR\)\)$/);
    // the groups, their forms and the held edit are the same
    expect(m.settings.groups).toBe(groups);
    expect(group()).toBe(before);
    expect(m.plugin.commands.transactions.has(`setting:device/${held}`)).toBe(true);
    before.form.commit(held);
    await m.plugin.commands.transactions.idle();
    // another row's help is the param's own
    expect(m.settings.help('pixelScale', param)).toBeUndefined();
  });
});
