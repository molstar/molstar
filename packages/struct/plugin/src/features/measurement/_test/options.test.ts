/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A measurement read and edited (plugin › Measurements, Read): `measurement.list`'s value, points, visibility and own
// options; `measurement.set-options { ref }` per option (v5's per-measurement params), one step a run, a gesture's runs
// one step, an option the kind has not refused.

import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { Focus } from '../../focus/index.js';
import { type MeasurementInfo, Measurement } from '../index.js';
import { Tools } from '../../tools/index.js';
import { Selection } from '../../selection/index.js';
import {
  clearScene,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../../models/_test/scene-fixture.js';
import { QueryLanguages } from '../../../selection/languages.js';
import { fakeFont } from '../../../selection/_test/font.js';

let p: SceneTestPlugin;
beforeAll(async () => {
  fakeFont();
  p = await sceneTestPlugin({ features: [...sceneFeatures(), QueryLanguages, Selection, Focus, Tools, Measurement] });
});
afterAll(async () => {
  await p.dispose();
  setCanvasModule(undefined);
  clearFontAtlasCache();
});
beforeEach(async () => {
  await load1cbs(p.engine);
  await p.settle();
});
afterEach(async () => {
  // every measurement's options back to the manager's defaults (a shuffled order: no test sees another's)
  await p.run('measurement.set-options', { values: { distanceUnitLabel: '\u212B', textColor: 0 } });
  await clearScene(p.engine);
  await p.settle();
});

const list = async () => (await p.run<readonly MeasurementInfo[]>('measurement.list')).data ?? [];
const steps = () => p.models.history.steps.value.length;
const add = async (kind: string, targets: readonly string[]) =>
  (await p.run<{ ref: string }>('measurement.add', { kind, targets })).data!.ref;

describe('measurement.list (plugin › Measurements, Read)', () => {
  it('each with its kind, value, points by name and target, shown, its own options', async () => {
    await add('distance', ['A:1.CA', 'A:2.CA']);
    await add('angle', ['A:1.CA', 'A:2.CA', 'A:3.CA']);
    await add('label', ['ligand']);
    const [d, a, l] = await list();
    expect(d.kind).toBe('distance');
    expect(d.value).toMatch(/^\d+\.\d\d Å$/);
    expect(d.points.map((x) => x.name)).toEqual(['CA · PRO 1 · A', 'CA · ASN 2 · A']);
    expect(d.points[0].target.select).toHaveProperty('bundle');
    expect(d.visible).toBe(true);
    expect(Object.keys(d.style.values)).toEqual([
      'customText',
      'unitLabel',
      'textColor',
      'textSize',
      'linesColor',
      'linesSize',
    ]);
    expect(d.style.params.linesSize.label).toBe('Line width');
    expect(a.value).toMatch(/^\d+\.\d\d°$/);
    expect(Object.keys(a.style.values)).toEqual(['customText', 'textColor', 'textSize', 'color', 'linesSize']);
    expect(l.value).toBeUndefined();
    expect(l.points.map((x) => x.name)).toEqual(['REA 200 · A [B in the file]']);
  });

  it('hidden: `visible` follows `measurement.set-visibility`', async () => {
    const ref = await add('distance', ['A:1.CA', 'A:2.CA']);
    await p.run('measurement.set-visibility', { ref, visible: false });
    expect((await list())[0].visible).toBe(false);
  });
});

describe('measurement.add from the picks (F-MEAS-1)', () => {
  it('too few picked: refused in the plugin, nothing made', async () => {
    await p.run('selection.set', { target: 'A:1.CA', granularity: 'element' });
    const r = await p.plugin.commands.run('measurement.add', { kind: 'angle' });
    expect(r.ok).toBe(false);
    expect(r.detail?.code).toBe('struct.measurement.needs-atoms');
    expect(await list()).toEqual([]);
    await p.run('selection.clear');
  });

  it('an undo of an add: the list is fresh, without it', async () => {
    await add('distance', ['A:1.CA', 'A:2.CA']);
    expect(await list()).toHaveLength(1);
    await p.run('history.undo');
    expect(await list()).toEqual([]);
  });
});

describe('measurement.set-options { ref } (v5: each measurement its own options)', () => {
  const cases: readonly [string, Record<string, unknown>][] = [
    ['the label text', { customText: 'Salt bridge' }],
    ['the text color', { textColor: 0xff0000 }],
    ['the text size', { textSize: 1.5 }],
    ['the unit', { unitLabel: 'nm' }],
    ['the line color', { linesColor: 0x0000ff }],
    ['the line width', { linesSize: 0.2 }],
  ];
  for (const [what, values] of cases) {
    it(`${what}: set on that measurement alone, one step, undone`, async () => {
      const ref = await add('distance', ['A:1.CA', 'A:2.CA']);
      const other = await add('distance', ['A:3.CA', 'A:4.CA']);
      const before = steps();
      const r = await p.run('measurement.set-options', { ref, values });
      expect(r.changed).toBe(true);
      expect(steps()).toBe(before + 1);
      const [one, two] = await list();
      expect(one.style.values).toMatchObject(values);
      expect(two.style.values).not.toMatchObject(values);
      expect(two.ref).toBe(other);
      expect((await p.run('measurement.set-options', { ref, values })).changed).toBe(false);
      await p.run('history.undo');
      expect((await list())[0].style.values).not.toMatchObject(values);
    });
  }

  it("the unit is the distance's value too", async () => {
    const ref = await add('distance', ['A:1.CA', 'A:2.CA']);
    await p.run('measurement.set-options', { ref, values: { unitLabel: 'Ang' } });
    expect((await list())[0].value).toMatch(/ Ang$/);
  });

  it("an angle's color", async () => {
    const ref = await add('angle', ['A:1.CA', 'A:2.CA', 'A:3.CA']);
    await p.run('measurement.set-options', { ref, values: { color: 0x00ff00 } });
    expect((await list())[0].style.values.color).toBe(0x00ff00);
  });

  it('a gesture’s runs (a slider’s drag) are one step', async () => {
    const ref = await add('distance', ['A:1.CA', 'A:2.CA']);
    const before = steps();
    for (const textSize of [0.6, 0.8, 1.2]) {
      await p.plugin.commands.run('measurement.set-options', { ref, values: { textSize } }, { gesture: 'drag-1' });
    }
    await p.run('measurement.list');
    await p.run('history.undo');
    expect((await list())[0].style.values.textSize).toBe(0.5);
    expect(steps()).toBeLessThanOrEqual(before + 1);
  });

  it('an option the kind has not: refused, naming it', async () => {
    const ref = await add('label', ['ligand']);
    const r = await p.plugin.commands.run('measurement.set-options', { ref, values: { linesSize: 1 } });
    expect(r).toMatchObject({ ok: false, code: 'invalid', field: 'values' });
    expect(r.detail?.code).toBe('struct.measurement.no-option');
    expect(r.message).toBe("A label has no option 'linesSize'");
  });

  const bad: readonly [Record<string, unknown>, string][] = [
    [{ textSize: 'x' }, 'values.textSize'],
    [{ linesSize: -1 }, 'values.linesSize'],
    [{ textColor: 'red' }, 'values.textColor'],
  ];
  for (const [values, field] of bad) {
    it(`a value its definition refuses (${JSON.stringify(values)}): refused before anything runs`, async () => {
      const ref = await add('distance', ['A:1.CA', 'A:2.CA']);
      const before = steps();
      const r = await p.plugin.commands.run('measurement.set-options', { ref, values });
      expect(r).toMatchObject({ ok: false, code: 'invalid', field });
      expect(r.detail?.code).toBe('struct.measurement.bad-value');
      expect(steps()).toBe(before);
    });
  }

  it('every measurement’s options are checked too', async () => {
    const r = await p.plugin.commands.run('measurement.set-options', { values: { textColor: 'red' } });
    expect(r).toMatchObject({ ok: false, field: 'values.textColor' });
  });

  it('without ref: every measurement’s options, as before', async () => {
    await add('distance', ['A:1.CA', 'A:2.CA']);
    const r = await p.run('measurement.set-options', { values: { distanceUnitLabel: 'nm' } });
    expect(r.changed).toBe(true);
    expect((await list())[0].style.values.unitLabel).toBe('nm');
  });
});
