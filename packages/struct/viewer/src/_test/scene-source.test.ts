/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructPlugin } from '@molstar/struct-plugin';
import { statusBridge } from '../status.js';
import { SceneInspectorModel } from '../views/scene/scene-inspector.js';
import { defaultPlugin, load1cbs, labelsOf } from './fixture.js';

// A structure's source controls in Scene's inspector (viewer › Scene › Inspector › Source), headless, a test per
// control: v5's Source panel's type (the model, an assembly, symmetry), the model of several, the custom properties.

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(async () => {
  await plugin?.dispose();
});

let model: SceneInspectorModel | undefined;
let ran: { id: string; args: Record<string, unknown> }[] = [];
/** The last switch run (the reads after it, `trajectory.get` and `structure.list-properties`, left out). */
const lastSet = () => ran.filter((x) => !x.id.endsWith('.get') && !x.id.endsWith('list-properties')).at(-1);
/** What `structure.list-properties` answers in a test (the plugin's own lists the engine's providers: none here). */
let listed: object[] | undefined;
/** The next list's answer waits for this (a slow read). */
let hold: Promise<void> | undefined;
const picked = new State<string | undefined>(undefined);
afterEach(async () => {
  model?.dispose();
  model = undefined;
  ran = [];
  listed = undefined;
  picked.set(undefined);
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

function make() {
  model = new SceneInspectorModel(
    {
      plugin,
      run: (id, args = {}, options) => {
        ran.push({ id, args: args as Record<string, unknown> });
        if (id === 'structure.list-properties' && listed) {
          const value = listed;
          const wait = hold;
          hold = undefined;
          return (wait ?? Promise.resolve()).then(() => ({ ok: true, value }) as never);
        }
        return (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<never> }).run(id, args, {
          ...options,
          origin: 'person',
        });
      },
    },
    picked,
  );
  return model;
}

async function read() {
  for (let k = 0; k < 4; k++) {
    await plugin.settle();
    await model?.reading;
    await new Promise((r) => setTimeout(r, 0));
  }
}

const structureId = () => plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
type Engine = { host: { engine: { state: { data: { cells: Map<string, any> } } } } };
const typeParams = (ref: string) =>
  (
    (plugin as unknown as Engine).host.engine.state.data.cells.get(ref)?.transform.params as {
      type: { name: string; params: Record<string, unknown> };
    }
  ).type;
const typeOf = (ref: string) => typeParams(ref).name;

/** The structure's frame as the plugin says it. */
async function frameOf() {
  const r = await plugin.commands.run('trajectory.get', { structure: structureId() });
  return (r as { value?: { frame: number } }).value?.frame;
}

async function inspectStructure() {
  const m = make();
  picked.set(structureId());
  await read();
  return m.current.value!.source!;
}

/** Two models of two atoms each, as an NMR entry's. */
const TwoModels = [
  'MODEL        1',
  'ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N',
  'ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00  0.00           C',
  'ENDMDL',
  'MODEL        2',
  'ATOM      1  N   ALA A   1       0.100   0.000   0.000  1.00  0.00           N',
  'ATOM      2  CA  ALA A   1       1.558   0.000   0.000  1.00  0.00           C',
  'ENDMDL',
  'END',
].join('\n');

describe("a structure's source (v5's Source panel)", () => {
  it("the type is the structure's own definition's: the model runs structure.set-assembly, the node follows", async () => {
    await load1cbs(plugin);
    const source = await inspectStructure();
    const form = source.type!;
    const options = (form.params.type as { select: { options: [string, string][] } }).select.options.map((o) => o[0]);
    expect(options).toEqual(expect.arrayContaining(['model', 'assembly', 'symmetry-mates', 'symmetry']));
    form.set('type', { name: 'model', params: {} } as never);
    await read();
    expect(lastSet()).toMatchObject({ id: 'structure.set-assembly', args: { assembly: 'model' } });
    expect(typeOf(structureId())).toBe('model');
    expect((form.values.value.type as { name: string }).name).toBe('model');
  });

  it('the eye flipped (no new version, no read): the Source follows the node at once', async () => {
    await load1cbs(plugin);
    const source = await inspectStructure();
    const follow = vi.spyOn(source, 'follow');
    const eye = (visible: boolean) => {
      const id = model!.current.value!.node.value.id;
      const commands = () => plugin.commands as never;
      void plugin.commands.transactions.edit(plugin.models.scene.eyeSpec(id, commands), visible);
    };
    eye(false);
    expect(follow).toHaveBeenCalled();
    await plugin.commands.transactions.idle();
    await read();
    eye(true);
    await plugin.commands.transactions.idle();
    await read();
    follow.mockRestore();
  });

  it('an assembly by its id, the first when none is given: structure.set-assembly', async () => {
    await load1cbs(plugin);
    const source = await inspectStructure();
    source.type!.set('type', { name: 'model', params: {} } as never);
    await read();
    source.type!.set('type', { name: 'assembly', params: {} } as never);
    await read();
    expect(lastSet()).toMatchObject({ id: 'structure.set-assembly', args: { assembly: '1' } });
    expect(typeOf(structureId())).toBe('assembly');
  });

  it("the type's own params go with it, as v5's whole `type`: on the model, and changed on the same assembly", async () => {
    await load1cbs(plugin);
    const source = await inspectStructure();
    source.type!.set('type', { name: 'model', params: { dynamicBonds: true } } as never);
    await read();
    expect(lastSet()).toMatchObject({
      id: 'structure.set-assembly',
      args: { assembly: 'model', params: { dynamicBonds: true } },
    });
    expect(typeParams(structureId())).toMatchObject({ name: 'model', params: { dynamicBonds: true } });
    source.type!.set('type', { name: 'assembly', params: { id: '1' } } as never);
    await read();
    const steps = plugin.models.history.steps.value.length;
    // the same assembly, a param changed: applied, not "unchanged"
    source.type!.set('type', { name: 'assembly', params: { id: '1', mergeBySymmetry: true } } as never);
    await read();
    expect(lastSet()).toMatchObject({ args: { assembly: '1', params: { mergeBySymmetry: true } } });
    expect(typeParams(structureId()).params).toMatchObject({ id: '1', mergeBySymmetry: true });
    expect(plugin.models.history.steps.value).toHaveLength(steps + 1);
  });

  it("v5's hierarchy preset: the engine's presets, applied to the structure (structure.apply-hierarchy, one step)", async () => {
    await load1cbs(plugin);
    const first = structureId();
    const source = await inspectStructure();
    const form = source.hierarchy!;
    const options = (form.params.preset as unknown as { options: [string, string][] }).options.map((o) => o[0]);
    expect(options).toEqual(expect.arrayContaining(['preset-trajectory-default', 'preset-trajectory-unitcell']));
    form.set('preset', 'preset-trajectory-unitcell' as never);
    const steps = plugin.models.history.steps.value.length;
    const r = await source.applyHierarchy();
    await read();
    expect(r?.ok).toBe(true);
    expect(lastSet()).toMatchObject({
      id: 'structure.apply-hierarchy',
      args: { structure: first, preset: 'preset-trajectory-unitcell' },
    });
    expect(structureId()).not.toBe(first);
    expect(plugin.models.history.steps.value).toHaveLength(steps + 1);
  });

  it('symmetry mates with their radius: structure.set-symmetry', async () => {
    await load1cbs(plugin);
    const source = await inspectStructure();
    source.type!.set('type', { name: 'symmetry-mates', params: { radius: 3 } } as never);
    await read();
    expect(lastSet()).toMatchObject({
      id: 'structure.set-symmetry',
      args: { symmetry: 'symmetry-mates', params: { radius: 3 } },
    });
    expect(typeOf(structureId())).toBe('symmetry-mates');
  });

  it('the model of several (1-based): structure.set-model; one model has none', async () => {
    await load1cbs(plugin);
    expect((await inspectStructure()).model.value).toBeUndefined();
    await plugin.commands.run('session.clear', { confirm: true });
    model?.dispose();
    const r = await plugin.api.data.loadData(
      { data: TwoModels, format: 'pdb', hierarchy: 'model' },
      { origin: 'host' },
    );
    if (!r.ok) throw new Error(r.message);
    await plugin.settle();
    const source = await inspectStructure();
    const form = source.model.value!;
    expect(form.values.value.model).toBe(1);
    form.set('model', 2 as never);
    await read();
    expect(ran.find((x) => x.id === 'structure.set-model')).toMatchObject({ args: { model: 1 } });
    expect(source.model.value!.values.value.model).toBe(2);

    // its slider dragged: the scene follows, the latest while a run goes on, one step at the release
    const slider = source.model.value!;
    const steps = () => plugin.models.history.steps.value.length;
    const before = steps();
    slider.begin('model');
    slider.set('model', 1 as never);
    await read();
    expect(await frameOf()).toBe(0);
    expect(source.model.value).toBe(slider);
    slider.commit('model');
    await read();
    expect([await frameOf(), steps()]).toEqual([0, before + 1]);
    // many values while one is applied: never a queue
    ran = [];
    slider.begin('model');
    for (const v of [2, 1, 2, 1, 2]) slider.set('model', v as never);
    await read();
    expect(ran.filter((x) => x.id === 'structure.set-model').length).toBeLessThanOrEqual(2);
    expect(await frameOf()).toBe(1);
    // cancelled: the scene has the model before, no step
    slider.cancel('model');
    await read();
    expect([await frameOf(), slider.values.value.model, steps()]).toEqual([0, 1, before + 1]);
  });

  it('a radius of the type dragged: the structure follows, one step; cancelled, the one before', async () => {
    await load1cbs(plugin);
    const source = await inspectStructure();
    const form = source.type!;
    form.set('type', { name: 'symmetry-mates', params: { radius: 3 } } as never);
    await read();
    const steps = () => plugin.models.history.steps.value.length;
    const before = steps();
    const path = 'type:symmetry-mates/radius';
    form.begin(path);
    form.setAt(path, 4);
    await read();
    expect(typeParams(structureId()).params.radius).toBe(4);
    form.setAt(path, 5);
    await read();
    expect(typeParams(structureId()).params.radius).toBe(5);
    form.commit(path);
    await read();
    expect([typeParams(structureId()).params.radius, steps()]).toEqual([5, before + 1]);
    form.begin(path);
    form.setAt(path, 8);
    await read();
    form.cancel(path);
    await read();
    expect([typeParams(structureId()).params.radius, steps()]).toEqual([5, before + 1]);
    expect((form.values.value.type as any).params.radius).toBe(5);
  });

  it('a cancelled drag gives back the selection and the focus its structures made again took', async () => {
    const run = (id: string, args: object) =>
      (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<{ ok: boolean }> }).run(
        id,
        args,
        {
          origin: 'person',
        },
      );
    const { selection, focus } = plugin.models;
    const state = () => ({
      selected: selection.summary.value.label,
      focus: focus.state?.target,
      focused: (plugin as any).host.engine.managers.structure.focus.current?.loci.elements.length,
    });
    const drags = async (form: {
      begin(p: string): void;
      setAt(p: string, v: never): void;
      cancel(p: string): void;
    }) => {
      const [path, to] = 'type' in (form as any).params ? ['type:symmetry-mates/radius', 9] : ['model', 2];
      const before = state();
      expect(before.focus).toBeTruthy();
      expect(before.focused).toBeGreaterThan(0);
      form.begin(path as string);
      form.setAt(path as string, to as never);
      await read();
      form.cancel(path as string);
      await read();
      expect(state()).toEqual(before);
      // somebody's own selection meanwhile stays
      form.begin(path as string);
      form.setAt(path as string, to as never);
      await read();
      await run('selection.clear', {});
      await read();
      form.cancel(path as string);
      await read();
      expect(selection.hasAtoms).toBe(false);
    };

    await load1cbs(plugin);
    const source = await inspectStructure();
    source.type!.set('type', { name: 'symmetry-mates', params: { radius: 3 } } as never);
    await read();
    // scattered, more ranges than an address keeps
    const scattered = Array.from({ length: 60 }, (_, i) => `A:${2 * i + 3}`).join(', ');
    expect((await run('selection.set', { target: scattered })).ok).toBe(true);
    expect((await run('focus.set', { target: 'A:15' })).ok).toBe(true);
    await drags(source.type as never);

    await plugin.commands.run('session.clear', { confirm: true });
    model?.dispose();
    await plugin.api.data.loadData({ data: TwoModels, format: 'pdb', hierarchy: 'model' }, { origin: 'host' });
    await plugin.settle();
    const nmr = await inspectStructure();
    expect((await run('selection.set', { target: 'A:1' })).ok).toBe(true);
    expect((await run('focus.set', { target: 'A:1' })).ok).toBe(true);
    await drags(nmr.model.value as never);
  });

  it('a drag says nothing until it ends: one line with its Undo, none when cancelled', async () => {
    await plugin.api.data.loadData({ data: TwoModels, format: 'pdb', hierarchy: 'model' }, { origin: 'host' });
    await plugin.settle();
    const slider = (await inspectStructure()).model.value!;
    const bridge = statusBridge(plugin);
    try {
      const said: (string | undefined)[] = [];
      const off = bridge.status.current.listen((c) => said.push(c?.text));
      const logged = () => {
        plugin.models.log.flush();
        return plugin.models.log.entries.value.filter((e) => /model \d of/i.test(e.text)).length;
      };
      const before = logged();
      slider.begin('model');
      for (const v of [2, 1, 2]) {
        slider.set('model', v as never);
        await read();
      }
      expect([said, logged()]).toEqual([[], before]);
      slider.commit('model');
      await read();
      expect(said).toHaveLength(1);
      expect(said[0]).toMatch(/model 2 of 2/i);
      expect(labelsOf(plugin, bridge.status.current.value?.actions)).toEqual(['Undo']);
      expect(logged()).toBe(before + 1);
      said.length = 0;
      slider.begin('model');
      slider.set('model', 1 as never);
      await read();
      slider.cancel('model');
      await read();
      expect([said, logged(), await frameOf()]).toEqual([[], before + 1, 1]);
      off();
    } finally {
      bridge.dispose();
    }
  });

  it('the custom properties that apply, each computed on a press with its own params: structure.compute-properties', async () => {
    // the engine's providers are an extension's (the plugin's own test lists real ones): two listed here
    listed = [
      { id: 'test-property', label: 'Test property', state: 'absent', params: {} },
      {
        id: 'test-levels',
        label: 'Test levels',
        state: 'failed',
        issue: { code: 'struct.properties.failed', message: 'the service is down' },
        params: { level: PD.Numeric(1, { min: 0, max: 9 }) },
      },
    ];
    await load1cbs(plugin);
    const source = await inspectStructure();
    expect(ran.some((x) => x.id === 'structure.list-properties')).toBe(true);
    const [plain, levels] = source.properties.value;
    expect(plain).toMatchObject({ id: 'test-property', form: undefined });
    expect(levels.issue?.message).toBe('the service is down');
    await source.compute('test-property');
    expect(ran.find((x) => x.id === 'structure.compute-properties')).toMatchObject({
      args: { structure: structureId(), properties: ['test-property'] },
    });
    levels.form!.set('level', 4 as never);
    await source.compute('test-levels');
    expect(ran.filter((x) => x.id === 'structure.compute-properties').at(-1)).toMatchObject({
      args: { properties: ['test-levels'], params: { 'test-levels': { level: 4 } } },
    });
  });

  it('a read overtaken by a newer one is dropped', async () => {
    await load1cbs(plugin);
    const source = await inspectStructure();
    let release!: () => void;
    hold = new Promise((r) => (release = r));
    listed = [{ id: 'old', label: 'Old', state: 'absent', params: {} }];
    const first = source.refresh();
    listed = [{ id: 'new', label: 'New', state: 'absent', params: {} }];
    await source.refresh();
    // the older read answers last
    release();
    await first;
    expect(source.properties.value.map((p) => p.id)).toEqual(['new']);
  });
});
