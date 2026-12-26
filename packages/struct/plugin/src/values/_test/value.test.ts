/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import type { StructPluginInternals } from '../../plugin.js';
import { ccp4Map, testStructPlugin } from '../../testing.js';
import { Volume } from '../../features/volume/index.js';
import type { LoadResult } from '../../load/types.js';

// `plugin.value` (plugin › Values): by a name, by the panel's key, followed. One plugin, emptied before each test.

let p: StructPluginInternals;
beforeAll(async () => {
  p = (await testStructPlugin({ features: [Volume], fixtures: ['1cbs_full.bcif'] } as never)) as StructPluginInternals;
});
afterAll(() => p.dispose());
beforeEach(async () => {
  await p.commands.run('session.clear', { confirm: true });
  await p.settle();
  p.models.history.clear();
});

const ok = async (r: Promise<{ ok: boolean; message?: string; value?: unknown }>) => {
  const out = await r;
  if (!out.ok) throw new Error(out.message);
  return out.value;
};
const run = (id: string, args: object = {}) => ok(p.commands.run(id as never, args as never));
const steps = () => p.models.history.steps.value.length;
const loadMap = (name = 'blob.ccp4') => ok(p.api.data.loadVolume({ file: ccp4Map(name) })) as Promise<LoadResult>;
const load1cbs = async (o: object = {}) => {
  await run('data.load-url', { url: 'fixture:1cbs_full.bcif', ...o });
  await p.settle();
};
const paramsOf = (ref: string) => p.host.engine.state.data.cells.get(ref)!.transform.params as any;
const nodes = () => {
  const out: { id: string; kind: string; label: string }[] = [];
  const visit = (list: readonly any[]) => {
    for (const n of list) {
      out.push(n);
      visit(p.models.scene.children(n.id).value);
    }
  };
  visit(p.models.scene.roots.value);
  return out;
};
const node = (label: string, kind = 'component') => nodes().find((n) => n.label === label && n.kind === kind)!;
const pictures = (label: string) =>
  p.models.scene.children(node(label).id).value.filter((n) => n.kind === 'representation');
const host = () => ({ run: (id: string, args: object, o: object) => p.commands.run(id as never, args as never, o) });

describe('an isovalue', () => {
  it('by "density", before there is one: said, followed as it comes, one step a change, taken to the limits', async () => {
    const level = p.value('density', 'isovalue');
    expect([level.status.value, level.limits.value.max]).toEqual(['absent', 1]);
    expect(level.message.value).toBe("Nothing is loaded yet: 'density' is followed as it comes");
    expect(await level.set(2)).toMatchObject({ ok: false, code: 'struct.value.nothing' });
    const map = await loadMap();
    await p.settle();
    expect([level.status.value, level.value.value, level.message.value]).toEqual(['ready', 1.5, undefined]);
    const { min, max, step } = level.limits.value;
    expect(step).toBe(0.01);
    expect(min).toBeLessThan(0);
    expect(max).toBeGreaterThan(2);
    const before = steps();
    expect(await level.set(2)).toEqual({ ok: true });
    const repr = map.made.find((m) => m.kind === 'volume-representation')!.ref;
    expect(paramsOf(repr).type.params.isoValue).toEqual({ kind: 'relative', relativeValue: 2 });
    expect(steps()).toBe(before + 1);
    expect(p.models.history.steps.value[0].origin).toMatchObject({ kind: 'person', pressed: true });
    await level.set(1e6);
    expect(level.value.value).toBe(max);
    expect(await level.set('much' as never)).toMatchObject({ ok: false, message: "'much' is no number" });
    await run('history.undo');
    expect(level.value.value).toBe(2);
    level.dispose();
  });

  it('is the one the panel edits: a drag of either shows in the other at once, one step for all of it', async () => {
    const map = await loadMap();
    const repr = map.made.find((m) => m.kind === 'volume-representation')!.ref;
    const level = p.value('density', 'isovalue');
    const path = 'type:isosurface/isoValue';
    const before = steps();
    for (const v of [1.6, 1.7, 1.8]) level.onChange(v);
    expect(level.value.value).toBe(1.8);
    expect(p.models.scene.pendingParam(repr, path)).toEqual({ kind: 'relative', relativeValue: 1.8 });
    const letGo = level.commit();
    expect(level.busy.value).toBe(true);
    expect(await letGo).toEqual({ ok: true });
    expect(steps()).toBe(before + 1);
    const row = p.models.scene.editParam(repr, path, 'volume.set-representation', host as never);
    row.update({ kind: 'relative', relativeValue: 0.5 });
    expect(level.value.value).toBe(0.5);
    await row.cancel();
    expect(level.value.value).toBe(1.8);
    level.dispose();
  });

  it('keeps its unit, whatever unit the panel writes in', async () => {
    const map = await loadMap();
    const repr = map.made.find((m) => m.kind === 'volume-representation')!.ref;
    const sigma = p.value('density', 'isovalue');
    const own = p.value('density', 'isovalue', { unit: 'absolute' });
    const { mean, sigma: s, max } = p.models.volumes.value[0].stats;
    expect(own.value.value).toBeCloseTo(mean + 1.5 * s, 5);
    expect(own.limits.value.max).toBeLessThanOrEqual(max + 1e-6);
    await run('volume.set-representation', {
      ref: repr,
      path: 'type.params.isoValue',
      value: { kind: 'absolute', absoluteValue: mean + 2 * s },
    });
    expect(sigma.value.value).toBeCloseTo(2, 3);
    await own.set(mean + s);
    expect(sigma.value.value).toBeCloseTo(1, 3);
    sigma.dispose();
    own.dispose();
  });

  it('gone in the middle of a drag: nothing is written, the rest of the press neither, and it is followed again', async () => {
    const map = await loadMap();
    const volume = map.made.find((m) => m.kind === 'volume')!.ref;
    const level = p.value('density', 'isovalue');
    level.onChange(2);
    await run('volume.remove', { ref: volume });
    expect(level.status.value).toBe('absent');
    expect(level.message.value).toBe("Nothing is loaded yet: 'density' is followed as it comes");
    await loadMap('other.ccp4');
    await p.settle();
    level.onChange(3);
    expect(await level.commit()).toMatchObject({ ok: false });
    expect([level.status.value, level.value.value]).toEqual(['ready', 1.5]);
    level.onChange(3);
    await level.commit();
    expect(level.value.value).toBe(3);
    level.dispose();
  });

  it('undone in the middle of a drag: what it sent is put back and the step before undone, the rest of the press does nothing', async () => {
    await loadMap();
    const level = p.value('density', 'isovalue');
    await level.set(1);
    level.onChange(2);
    await p.settle();
    await run('history.undo');
    level.onChange(2.5);
    expect(await level.commit()).toMatchObject({ ok: false, code: 'struct.value.cancelled' });
    expect(level.value.value).toBe(1.5);
    level.dispose();
  });

  it('two maps: which, by the names there are; the one followed stays', async () => {
    await loadMap('a.ccp4');
    const level = p.value('map', 'isovalue');
    await level.set(2);
    await loadMap('b.ccp4');
    await p.settle();
    expect(level.value.value).toBe(2);
    expect(level.message.value).toMatch(/^'map' is 1 more there now: this is still '/);
    const other = p.value('map', 'isovalue');
    expect(other.status.value).toBe('absent');
    const names = [...other.message.value!.matchAll(/'([^']+)'/g)].map((m) => m[1]).slice(1);
    expect(names).toHaveLength(2);
    const values = names.map((n) => p.value(n, 'isovalue'));
    expect(values.map((v) => v.value.value)).toEqual([2, 1.5]);
    const wrong = p.value(`${names[0]}x`, 'isovalue');
    expect(wrong.message.value).toContain(`Did you mean '${names[0]}'?`);
    for (const v of [level, other, wrong, ...values]) v.dispose();
  });

  it('an element that says only that it moves is let go of once it rests', async () => {
    await loadMap();
    const level = p.value('density', 'isovalue');
    const before = steps();
    vi.useFakeTimers();
    level.onChange(2);
    level.onChange(2.2);
    await vi.advanceTimersByTimeAsync(3100);
    vi.useRealTimers();
    await p.commands.transactions.idle();
    expect(steps()).toBe(before + 1);
    expect(level.value.value).toBe(2.2);
    level.dispose();
  });
});

describe('what it follows', () => {
  it('there and back, said by no `change`: let go of as it rests, though it was let go of before', async () => {
    await loadMap();
    const level = p.value('density', 'isovalue');
    level.onChange(2);
    await level.commit();
    vi.useFakeTimers();
    try {
      level.onChange(3);
      level.onChange(2);
      expect(p.commands.transactions.pending.value).toBe(1);
      await vi.advanceTimersByTimeAsync(3100);
      expect(p.commands.transactions.pending.value).toBe(0);
    } finally {
      vi.useRealTimers();
    }
    level.dispose();
  });

  it('what it was and has not: the words it has, there or not yet', async () => {
    const style = p.value('density', 'style');
    const said = "'density' has no style. It has color, opacity, visible, isovalue";
    expect(style.message.value).toBe(said);
    await loadMap();
    expect(style.message.value).toBe(said);
    await load1cbs();
    expect(style.message.value).toBe(said);
    const level = p.value('ligand', 'isovalue');
    expect(level.message.value).toBe("'ligand' has no isovalue. It has color, opacity, visible, colorBy, style");
    for (const v of [style, level]) v.dispose();
  });

  it('of the second of two by its number; the first gone, it stays; it gone, the other is said; undone, it is back', async () => {
    await load1cbs();
    await load1cbs({ copy: true });
    const both = p.value('ligand', 'color');
    expect(both.message.value).toContain("'#1/Ligand', '#2/Ligand'");
    const second = p.value('1CBS (2)/Ligand', 'color');
    const named = p.value('#2/Ligand', 'color');
    await named.set('teal');
    expect(second.value.value).toBe('#008080');
    const [a, b] = nodes().filter((n) => n.kind === 'structure');
    await run('structure.remove', { structure: a.id });
    expect([second.value.value, named.value.value, both.value.value]).toEqual(['#008080', '#008080', '#008080']);
    expect(both.message.value).toBeUndefined();
    await run('history.undo');
    // the one followed stays, there twice again
    expect(both.value.value).toBe('#008080');
    await run('structure.remove', { structure: b.id });
    expect(both.message.value).toMatch(/^What 'ligand' was is gone: this is '#1\/Ligand'/);
    expect(both.value.value).not.toBe('#008080');
    await run('history.undo');
    expect(both.value.value).toBe('#008080');
    for (const v of [both, second, named]) v.dispose();
  });

  it('another name, an emptied scene, a scene without its like', async () => {
    await loadMap();
    const level = p.value('density', 'isovalue');
    const color = p.value('density', 'color');
    await level.set(2);
    await run('session.clear', { confirm: true });
    expect([level.status.value, color.status.value]).toEqual(['absent', 'absent']);
    await load1cbs();
    expect(level.message.value).toBe('Nothing there has an isovalue yet');
    expect(await level.set(2)).toMatchObject({ ok: false, code: 'struct.value.none-yet' });
    const ligand = p.value('Ligand', 'color');
    await run('component.rename', { ref: node('Ligand').id, label: 'Retinoic acid' });
    expect(ligand.message.value).toMatch(/^Nothing there is called 'Ligand'\. There is '/);
    expect(await ligand.set('red')).toMatchObject({ ok: false, code: 'struct.value.no-name' });
    await run('history.undo');
    expect(ligand.status.value).toBe('ready');
    for (const v of [level, color, ligand]) v.dispose();
  });

  it('disposed, or with its plugin: absent, and it says so', async () => {
    await loadMap();
    const level = p.value('density', 'isovalue');
    level.dispose();
    expect([level.status.value, level.value.value]).toEqual(['absent', undefined]);
    expect(level.message.value).toBe('It is disposed: ask plugin.value for another');
  });

  it('disposed: nothing more is told or sent, an open edit is let go of', async () => {
    await loadMap();
    const level = p.value('density', 'isovalue');
    let told = 0;
    level.value.listen(() => told++);
    level.onChange(2);
    level.dispose();
    const was = told;
    await p.commands.transactions.idle();
    const other = p.value('density', 'isovalue');
    expect(other.value.value).toBe(2);
    await other.set(1);
    level.onChange(3);
    expect(await level.set(3)).toMatchObject({ ok: false });
    await p.commands.transactions.idle();
    expect([told, other.value.value]).toEqual([was, 1]);
    other.dispose();
  });

  it('a refusal is told in both: the row’s, the page’s', async () => {
    const map = await loadMap();
    const repr = map.made.find((m) => m.kind === 'volume-representation')!.ref;
    const level = p.value('density', 'isovalue');
    const stop = vi.spyOn(p.commands, 'run').mockResolvedValue({ ok: false, code: 'x', message: 'Refused.' } as never);
    const failed = await level.set(2);
    stop.mockRestore();
    expect(failed).toMatchObject({ ok: false, code: 'struct.value.failed', message: 'Refused.' });
    expect([level.status.value, level.message.value, level.value.value]).toEqual(['failed', 'Refused.', 1.5]);
    expect(p.commands.transactions.state(`cell:${repr}/type:isosurface/isoValue`).value?.phase).toBe('failed');
    await level.set(1);
    expect([level.status.value, level.message.value]).toEqual(['ready', undefined]);
    level.dispose();
  });
});

describe('a color', () => {
  it('of a component: a theme is said, a color takes its place, the panel’s own row of it shows it', async () => {
    await load1cbs();
    const color = p.value('polymer', 'color');
    expect(color.of.value).toBe('Polymer');
    expect(color.status.value).toBe('ready');
    expect(color.value.value).toBeUndefined();
    expect(color.message.value).toMatch(/^Colored by .+: a color here takes its place$/);
    const before = steps();
    expect(await color.set('orange')).toEqual({ ok: true });
    const [picture] = pictures('Polymer');
    expect(paramsOf(picture.id).colorTheme).toMatchObject({ name: 'uniform', params: { value: 0xffa500 } });
    expect([color.value.value, color.message.value, steps()]).toEqual(['#ffa500', undefined, before + 1]);
    const inner = 'colorTheme:uniform/value';
    color.onChange('#00ff00');
    expect(p.models.scene.pendingParam(picture.id, inner)).toBe(0x00ff00);
    await color.commit();
    const row = p.models.scene.editParam(picture.id, inner, 'representation.update', host as never);
    row.update(0x0000ff);
    expect(color.value.value).toBe('#0000ff');
    await row.commit();
    expect(color.value.value).toBe('#0000ff');
    expect(await color.set('orang')).toEqual({
      ok: false,
      code: 'struct.value.refused',
      message: "No color 'orang': a CSS name or '#ff8800'; did you mean 'orange'?",
    });
    color.dispose();
  });

  it('by element is the carbons’: the other atoms keep theirs', async () => {
    await load1cbs();
    const [picture] = pictures('Ligand');
    expect(paramsOf(picture.id).colorTheme.name).toBe('element-symbol');
    const color = p.value('Ligand', 'color');
    await color.set('#ff8800');
    expect(color.value.value).toBe('#ff8800');
    expect(paramsOf(picture.id).colorTheme).toMatchObject({
      name: 'element-symbol',
      params: { carbonColor: { name: 'uniform', params: { value: 0xff8800 } } },
    });
    color.dispose();
  });

  it('of several pictures is one, in one step; a cancel and an undo give each its own back', async () => {
    await load1cbs();
    await run('representation.set', { target: 'ligand', type: 'spacefill' });
    const list = pictures('Ligand').map((n) => n.id);
    expect(list).toHaveLength(2);
    await run('representation.update', { ref: list[1], path: 'colorTheme.name', value: 'uniform' });
    await run('representation.update', { ref: list[1], path: 'colorTheme.params.value', value: 0x123456 });
    const themes = () => JSON.stringify(list.map((r) => paramsOf(r).colorTheme));
    const was = themes();
    const before = steps();
    const color = p.value('ligand', 'color');
    color.onChange('red');
    await p.settle();
    color.onChange('blue');
    await p.settle();
    expect(paramsOf(list[1]).colorTheme.params.value).toBe(0x0000ff);
    color.cancel();
    await p.commands.transactions.idle();
    expect(themes()).toBe(was);
    expect(steps()).toBe(before);
    await color.set('blue');
    expect(steps()).toBe(before + 1);
    expect(paramsOf(list[1]).colorTheme.params.value).toBe(0x0000ff);
    await run('history.undo');
    expect(themes()).toBe(was);
    color.dispose();
  });

  it('of one name in two structures: each by its path; of what has none, what does', async () => {
    await load1cbs();
    await load1cbs({ copy: true });
    const both = p.value('Ligand', 'color');
    expect(both.message.value).toBe("'Ligand' is 2 things there: '#1/Ligand', '#2/Ligand'. Name one");
    expect(await both.set('red')).toMatchObject({ ok: false, code: 'struct.value.several' });
    const second = p.value('1CBS (2)/Ligand', 'color');
    const numbered = p.value('#2/ligand', 'color');
    await second.set('red');
    expect(numbered.value.value).toBe('#ff0000');
    const none = p.value('Ligand', 'isovalue');
    expect(none.message.value).toBe("'Ligand' has no isovalue. It has color, opacity, visible, colorBy, style");
    expect(await none.set(1)).toMatchObject({ ok: false, code: 'struct.value.none' });
    for (const v of [both, second, numbered, none]) v.dispose();
  });
});

describe('what a page’s control does to it', () => {
  it('an element that ends with `set`, or takes the methods off: the next drag works', async () => {
    await loadMap();
    const level = p.value('density', 'isovalue');
    const { onChange, set, commit } = level;
    const before = steps();
    onChange(2);
    expect(await set(2.2)).toEqual({ ok: true });
    onChange(0.5);
    expect(await commit()).toEqual({ ok: true });
    expect([level.value.value, steps()]).toEqual([0.5, before + 2]);
    // spread on a control, as a field is
    expect({ ...level }.onChange).toBe(onChange);
    expect(Object.keys(level)).not.toContain('host');
    level.dispose();
  });

  it('two of one value at once: the one moved last is it, neither goes dead', async () => {
    await loadMap();
    const a = p.value('density', 'isovalue');
    const b = p.value('map', 'isovalue');
    a.onChange(2);
    b.onChange(1);
    a.onChange(2.5);
    await b.commit();
    expect(await a.commit()).toEqual({ ok: true });
    await p.commands.transactions.idle();
    expect([a.value.value, b.value.value]).toEqual([2.5, 2.5]);
    for (const v of [a, b]) v.dispose();
  });

  it('what it cannot be is said as it is asked, and by the release', async () => {
    const level = p.value('density', 'isovalue');
    level.onChange(2);
    expect(await level.commit()).toMatchObject({ ok: false, message: level.message.value });
    await loadMap();
    level.onChange('abc' as never);
    expect(level.message.value).toBe("'abc' is no number");
    expect(await level.commit()).toMatchObject({ ok: false, code: 'struct.value.refused' });
    level.onChange(1);
    expect(level.message.value).toBeUndefined();
    level.cancel();
    // a cancel is no release: one that never says it is still let go of
    vi.useFakeTimers();
    const other = p.value('density', 'isovalue', null as never);
    other.cancel();
    other.onChange(2);
    await vi.advanceTimersByTimeAsync(3100);
    vi.useRealTimers();
    await p.commands.transactions.idle();
    expect(p.commands.transactions.pending.value).toBe(0);
    for (const v of [level, other]) v.dispose();
    expect(await level.set(1)).toMatchObject({ ok: false, code: 'struct.value.refused' });
  });

  it('a session opened in the middle of a drag is as it was saved', async () => {
    await loadMap();
    const saved = (await run('session.save', {})) as { bytes: Uint8Array };
    const level = p.value('density', 'isovalue');
    level.onChange(2);
    await p.settle();
    await ok(p.api.session.open({ file: { name: 'a.molstar', bytes: saved.bytes } } as never) as never);
    level.onChange(3);
    expect(await level.commit()).toMatchObject({ ok: false, code: 'struct.value.cancelled' });
    expect([level.status.value, level.value.value]).toEqual(['ready', 1.5]);
    level.dispose();
  });
});

describe('several pictures as one', () => {
  const two = async (first: number, second: number) => {
    await load1cbs();
    await run('representation.set', { target: 'ligand', type: 'spacefill' });
    const refs = pictures('Ligand').map((n) => n.id);
    for (const [i, value] of [first, second].entries())
      await run('representation.update', {
        ref: refs[i],
        path: 'colorTheme',
        value: { name: 'uniform', params: { value } },
      });
    const colors = () => refs.map((r) => paramsOf(r)?.colorTheme.params.value);
    return { refs, colors };
  };

  it('that differ have no one color; the first’s own is a change too', async () => {
    const { refs, colors } = await two(0xff0000, 0x0000ff);
    const color = p.value('ligand', 'color');
    expect([color.value.value, color.message.value]).toEqual([
      undefined,
      'Its pictures differ in color: a color here is for all of them',
    ]);
    const before = steps();
    await color.set('#ff0000');
    expect([colors(), steps(), color.value.value]).toEqual([[0xff0000, 0xff0000], before + 1, '#ff0000']);
    await run('history.undo');
    expect(colors()).toEqual([0xff0000, 0x0000ff]);
    // a drag that ends on the first's
    color.onChange('green');
    await p.settle();
    color.onChange('#ff0000');
    await color.commit();
    expect(colors()).toEqual([0xff0000, 0xff0000]);
    const opacity = p.value('ligand', 'opacity');
    await run('representation.update', { ref: refs[1], path: 'type.params.alpha', value: 0.4 });
    await opacity.set(1);
    expect(refs.map((r) => paramsOf(r).type.params.alpha)).toEqual([1, 1]);
    for (const v of [color, opacity]) v.dispose();
  });

  it('refused half way, or taken back at once: every one as it was, no step', async () => {
    const { refs, colors } = await two(0xff0000, 0x0000ff);
    const color = p.value('ligand', 'color');
    const before = steps();
    const { run: real } = p.commands;
    const refuses = vi
      .spyOn(p.commands, 'run')
      .mockImplementation(((id: string, args: any, o: any) =>
        id === 'representation.update' && args.ref === refs[1]
          ? Promise.resolve({ ok: false, code: 'x', message: 'No.' })
          : (real as any).call(p.commands, id, args, o)) as never);
    expect(await color.set('green')).toMatchObject({ ok: false, message: 'No.' });
    refuses.mockRestore();
    expect([colors(), steps()]).toEqual([[0xff0000, 0x0000ff], before]);
    for (let turns = 0; turns < 6; turns++) {
      color.onChange('green');
      for (let i = 0; i < turns; i++) await Promise.resolve();
      color.cancel();
      await p.commands.transactions.idle();
      expect([colors(), steps()]).toEqual([[0xff0000, 0x0000ff], before]);
    }
    color.dispose();
  });

  it('what came, went or was renamed in the middle of a drag is there as it ends', async () => {
    const { refs } = await two(0xff0000, 0xff0000);
    const color = p.value('Ligand', 'color');
    color.onChange('green');
    await p.settle();
    await run('representation.set', { target: 'ligand', type: 'line', mode: 'add' }).catch(() => {});
    await color.commit();
    await color.set('blue');
    expect(pictures('Ligand').every((n) => paramsOf(n.id).colorTheme.params.value === 0x0000ff)).toBe(true);
    color.onChange('green');
    await p.settle();
    await run('representation.remove', { ref: refs[1] });
    await color.commit();
    expect(paramsOf(refs[0]).colorTheme.params.value).toBe(0x0000ff);
    color.onChange('green');
    await p.settle();
    await run('component.rename', { ref: node('Ligand').id, label: 'Drug' });
    await color.commit();
    expect(color.status.value).toBe('absent');
    color.dispose();
  });
});

describe('the rest of a picture', () => {
  it('its opacity and its style, each the panel’s row; a style takes the opacity’s place with it', async () => {
    await load1cbs();
    const opacity = p.value('Polymer', 'opacity');
    const style = p.value('Polymer', 'style');
    expect([opacity.value.value, opacity.limits.value, opacity.of.value, style.of.value]).toEqual([
      1,
      { min: 0, max: 1, step: 0.01 },
      'Polymer',
      'Polymer',
    ]);
    expect([opacity.kind, opacity.label, style.kind]).toEqual(['number', 'Opacity', 'choice']);
    const [picture] = pictures('Polymer');
    opacity.onChange(0.5);
    expect(p.models.scene.pendingParam(picture.id, 'type:cartoon/alpha')).toBe(0.5);
    await opacity.commit();
    expect(await opacity.set(7)).toEqual({ ok: true });
    expect(paramsOf(picture.id).type.params.alpha).toBe(1);
    await vi.waitFor(() => expect(style.choices.value.length).toBeGreaterThan(5));
    expect(style.choices.value.find((c) => c.value === 'cartoon')).toMatchObject({ label: 'Cartoon' });
    expect(await style.set('carton')).toMatchObject({
      ok: false,
      message: "No style 'carton': did you mean 'cartoon'?",
    });
    expect(await style.set('Spacefill')).toEqual({ ok: true });
    expect([style.value.value, paramsOf(picture.id).type.name]).toEqual(['spacefill', 'spacefill']);
    // bound again, to the new type's
    expect(await opacity.set(0.3)).toEqual({ ok: true });
    expect(paramsOf(picture.id).type).toMatchObject({ name: 'spacefill', params: { alpha: 0.3 } });
    for (const v of [opacity, style]) v.dispose();
  });

  it('what it is colored by is the color’s own key: a theme takes the color’s place, one step', async () => {
    await load1cbs();
    const by = p.value('Polymer', 'colorBy');
    const color = p.value('Polymer', 'color');
    await color.set('red');
    expect(by.value.value).toBe('uniform');
    await vi.waitFor(() => expect(by.choices.value.length).toBeGreaterThan(5));
    const before = steps();
    expect(await by.set('chain-id')).toEqual({ ok: true });
    expect([steps(), by.value.value, color.value.value]).toEqual([before + 1, 'chain-id', undefined]);
    expect(await by.set('chain')).toMatchObject({
      ok: false,
      message: "No coloring 'chain': did you mean 'chain-id'?",
    });
    await run('history.undo');
    expect(color.value.value).toBe('#ff0000');
    for (const v of [by, color]) v.dispose();
  });

  it('whether it is shown: its eye, of a structure, a component or a map', async () => {
    await load1cbs();
    await loadMap();
    const ligand = p.value('ligand', 'visible');
    const map = p.value('density', 'visible');
    expect([ligand.value.value, map.value.value]).toEqual([true, true]);
    expect(await ligand.set(false)).toEqual({ ok: true });
    expect(await map.set(false)).toEqual({ ok: true });
    expect([p.models.scene.get(node('Ligand').id)!.visible, map.value.value]).toEqual([false, false]);
    const opacity = p.value('density', 'opacity');
    await opacity.set(0.25);
    expect(opacity.value.value).toBe(0.25);
    for (const v of [ligand, map, opacity]) v.dispose();
  });
});

it('a name with a slash in it is read back as the message says it', async () => {
  await load1cbs();
  await load1cbs({ copy: true });
  for (const n of nodes().filter((x) => x.label === 'Ligand'))
    await run('component.rename', { ref: n.id, label: 'Site A/B' });
  const both = p.value('Site A/B', 'color');
  const [, name] = [...both.message.value!.matchAll(/'([^']+)'/g)].map((m) => m[1]);
  const one = p.value(name, 'color');
  expect([name, one.status.value]).toEqual(['#1/Site A/B', 'ready']);
  for (const v of [both, one]) v.dispose();
});

describe('what is written wrong', () => {
  const said = (fn: () => unknown) => {
    try {
      fn();
    } catch (e) {
      expect((e as { code?: string }).code).toBe('struct.value.unknown');
      return (e as Error).message;
    }
    return 'nothing thrown';
  };
  const value = (...a: unknown[]) => said(() => (p.value as (...a: unknown[]) => unknown)(...a));

  it('says the line to write', () => {
    expect(value('density', 'isoLevel')).toBe("There is no value 'isoLevel': write 'isovalue'");
    expect(value('density', 'isovalu')).toBe("There is no value 'isovalu': write 'isovalue'");
    expect(value('density', 'wetness')).toBe(
      "There is no value 'wetness'; there is color, opacity, visible, colorBy, style, isovalue",
    );
    expect(value('isovalue', 'density')).toBe(
      "The name comes first, then the word: plugin.value('density', 'isovalue')",
    );
    expect(value(undefined, 'color')).toBe(
      "What has a color comes first, by its name: plugin.value('ligand', 'color')",
    );
    expect(value('density', 'isovalue', { unit: 'rmsd' })).toBe("No unit 'rmsd': 'sigma' or 'absolute', the map's own");
  });

  it('names the feature that has the word', async () => {
    const bare = await testStructPlugin();
    const message = said(() => bare.value('density', 'isovalue'));
    expect(message).toContain("import { Volume } from '@molstar/struct-plugin/default'");
    await bare.dispose();
  });
});
