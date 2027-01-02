/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { CIF } from '@molstar/io/reader/cif';
import { trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import { Model } from '@molstar/model/model/structure';
import { Coordinates, type Frame, Time } from '@molstar/model/model/structure/coordinates';
import { CustomPropertyDescriptor } from '@molstar/model/model/custom-property';
import { DefaultAssetManager, type Asset } from '@molstar/core/util/assets';
import { Task } from '@molstar/core/task';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CustomModelProperty } from '../custom-model-property.js';
import type { CustomProperty } from '../custom-property.js';

/** Two models with the same topology: the second shares the first one's `customProperties`. */
async function models(): Promise<Model[]> {
  const atoms = [1, 2].map((m) => `ATOM 1 C CA ALA A 1 1 ${m} 0 0 1 10 1 ALA A CA ${m}`);
  const cif = `data_T
loop_
${'group_PDB id type_symbol label_atom_id label_comp_id label_asym_id label_entity_id label_seq_id Cartn_x Cartn_y Cartn_z occupancy B_iso_or_equiv auth_seq_id auth_comp_id auth_asym_id auth_atom_id pdbx_PDB_model_num'
  .split(' ')
  .map((c) => `_atom_site.${c}`)
  .join('\n')}
${atoms.join('\n')}
`;
  const parsed = await CIF.parseText(cif).run();
  if (parsed.isError) throw new Error(parsed.message);
  const trajectory = await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run();
  return [0, 1].map((i) => trajectory.getFrameAtIndex(i) as Model);
}

/** Three frames from coordinates that move a model of one atom. */
function framesOf(model: Model): Model[] {
  const frame = (i: number): Frame => ({
    elementCount: 1,
    time: Time(i, 'ps'),
    x: [i],
    y: [0],
    z: [0],
    xyzOrdering: { isIdentity: true },
  });
  const coordinates = Coordinates.create([0, 1, 2].map(frame), Time(1, 'ps'), Time(0, 'ps'));
  const moved = Model.trajectoryFromModelAndCoordinates(model, coordinates);
  return [0, 1, 2].map((i) => moved.getFrameAtIndex(i) as Model);
}

function provider(type: CustomModelProperty.Type, disposed: string[]) {
  const defaultParams = { tag: PD.Text('') };
  return CustomModelProperty.createProvider({
    label: 'Test',
    descriptor: CustomPropertyDescriptor({ name: `test-assets-${type}` }),
    type,
    defaultParams,
    getParams: () => defaultParams,
    isApplicable: () => true,
    obtain: async (_ctx, model, props) => {
      const name = `${Model.getNumInFile(model)}:${props.tag}`;
      const asset = { dispose: () => disposed.push(name) } as unknown as Asset.Wrapper;
      return { value: name, assets: [asset] };
    },
  });
}

const ctx: CustomProperty.Context = { runtime: SyncRuntimeContext, assetManager: new DefaultAssetManager() };

describe('CustomModelProperty assets', () => {
  it('a dynamic property keeps each model its own assets', async () => {
    const [m1, m2] = await models();
    expect(m2.customProperties).toBe(m1.customProperties);

    const disposed: string[] = [];
    const p = provider('dynamic', disposed);
    await p.attach(ctx, m1);
    await p.attach(ctx, m2);
    expect(p.get(m1).value).toBe('1:');
    expect(p.get(m2).value).toBe('2:');
    expect(disposed).toEqual([]);

    // new props on one model replace that model's assets only
    await p.attach(ctx, m2, { tag: 'x' });
    expect(disposed).toEqual(['2:']);

    m1.customProperties.dispose();
    expect(disposed.sort()).toEqual(['1:', '2:', '2:x']);

    // disposed assets are forgotten: new props do not dispose them again
    await p.attach(ctx, m1, { tag: 'z' });
    expect(disposed.sort()).toEqual(['1:', '2:', '2:x']);
  });

  it('a static property replaces the assets it shares', async () => {
    const [m1, m2] = await models();
    const disposed: string[] = [];
    const p = provider('static', disposed);
    await p.attach(ctx, m1);
    await p.attach(ctx, m2, { tag: 'x' });
    expect(p.get(m2).value).toBe('2:x');
    expect(disposed).toEqual(['1:']);
  });

  it('set() with new props disposes that model’s assets only', async () => {
    const [m1, m2] = await models();
    const disposed: string[] = [];
    const p = provider('dynamic', disposed);
    await p.attach(ctx, m1);
    await p.attach(ctx, m2);
    p.set(m2, { tag: 'y' });
    expect(disposed).toEqual(['2:']);
  });

  it('a per-model property is of a model of the file and of the frames that move it', async () => {
    const [m1, m2] = await models();
    const frames = framesOf(m2);
    // numbered as frames are, one as the file's other model; of the second still, moved again too
    expect(frames.map((m) => m.modelNum)).toEqual([0, 1, 2]);
    expect([m1, m2, ...frames, ...framesOf(frames[1])].map(Model.getNumInFile)).toEqual([1, 2, 2, 2, 2, 2, 2, 2]);

    const disposed: string[] = [];
    const p = provider('per-model', disposed);
    await p.attach(ctx, frames[1]);
    expect([m1, m2, ...frames].map((m) => p.get(m).value)).toEqual([undefined, '2:', '2:', '2:', '2:']);
    expect(p.get(frames[0])).toBe(p.get(m2));
    await p.attach(ctx, m1);
    expect([m1, m2].map((m) => p.get(m).value)).toEqual(['1:', '2:']);
    expect(disposed).toEqual([]);
    // read again for a frame: for its model, whose assets it replaces
    await p.attach(ctx, frames[2], { tag: 'x' });
    expect([m1, m2].map((m) => p.get(m).value)).toEqual(['1:', '2:x']);
    expect(disposed).toEqual(['2:']);
  });
});

describe('CustomModelProperty.attachToModels', () => {
  afterEach(() => {
    vi.useRealTimers();
  });

  /** Of a model of each of two files: what each read gives, or why it fails. */
  async function attach(...reads: (string | Error | undefined)[]) {
    const of = [(await models())[0], (await models())[0]];
    const asked: number[] = [];
    const p = CustomModelProperty.createProvider({
      ...provider('dynamic', []),
      type: 'dynamic',
      getParams: () => ({ tag: PD.Text('') }),
      isApplicable: (model) => reads[of.indexOf(model)] !== undefined,
      obtain: async (_ctx, model) => {
        asked.push(of.indexOf(model));
        const value = reads[of.indexOf(model)];
        if (typeof value !== 'string') throw value;
        return { value };
      },
    });
    const error = await CustomModelProperty.attachToModels(ctx, p, of).then(
      () => undefined,
      (e) => e,
    );
    return { values: of.map((m) => p.get(m).value), error, asked };
  }

  it('reads each it applies to; one that fails is without a value, and fails them all only alone', async () => {
    const [no, other] = [new Error('no'), new Error('other')];
    expect(await attach('a', 'b')).toMatchObject({ values: ['a', 'b'], error: undefined, asked: [0, 1] });
    expect(await attach(no, 'b')).toMatchObject({ values: [undefined, 'b'], error: undefined });
    expect(await attach('a', no)).toMatchObject({ values: ['a', undefined], error: undefined });
    expect((await attach(no, other)).error).toBe(no);
    // one it does not apply to is not asked, and is no reason to fail or not
    expect(await attach(undefined, 'b')).toMatchObject({ error: undefined, asked: [1] });
    expect((await attach(undefined, no)).error).toBe(no);
    expect(await attach(undefined, undefined)).toMatchObject({ error: undefined, asked: [] });
  });

  /** A property of a model of a file each, its value the model's number, read where `fails` does not say why not. */
  function numbers(fails: (model: Model) => string | undefined, isApplicable = (_: Model) => true) {
    const asked: Model[] = [];
    const p = CustomModelProperty.createProvider({
      ...provider('per-model', []),
      type: 'per-model',
      getParams: () => ({ tag: PD.Text('') }),
      isApplicable,
      obtain: async (_ctx, model) => {
        asked.push(model);
        const why = fails(model);
        if (why) throw new Error(why);
        return { value: `${model.modelNum}` };
      },
    });
    return { p, asked, attachTo: (...of: Model[]) => CustomModelProperty.attachToModels(ctx, p, of) };
  }

  it('a model that fails in a file read for another: the others are read, it is asked again after a minute', async () => {
    vi.useFakeTimers({ toFake: ['Date', 'performance'] });
    // the second model, and a third as a file of a model more would have it
    const [first, second] = await models();
    const third = { ...second, modelNum: 3 };
    let why: string | undefined = 'none of it';
    const { p, asked, attachTo } = numbers((m) => (m === second ? why : undefined));
    const of = [first, second, third];
    await attachTo(...of);
    await attachTo(...of);
    expect(asked).toEqual(of);
    expect(of.map((m) => p.get(m).value)).toEqual(['1', undefined, '3']);
    why = undefined;
    vi.advanceTimersByTime(61_000);
    await attachTo(...of);
    expect(asked).toEqual([...of, second]);
    expect(p.get(second).value).toBe('2');
  });

  it('a file that could not be read for a while is, beside one that was', async () => {
    vi.useFakeTimers({ toFake: ['Date', 'performance'] });
    const [[known], [other]] = [await models(), await models()];
    let why: string | undefined = 'offline';
    const { p, asked, attachTo } = numbers((m) => (m === other ? why : undefined));
    await attachTo(known, other);
    why = undefined;
    vi.advanceTimersByTime(50_000);
    // whatever the time of day was set to
    vi.setSystemTime(Date.now() - 3_600_000);
    await attachTo(known, other);
    expect([asked.length, p.get(other).value]).toEqual([2, undefined]);
    vi.advanceTimersByTime(20_000);
    await attachTo(known, other);
    expect([asked.length, p.get(other).value]).toEqual([3, '1']);
  });

  it('says whether there is something to read: what was asked for in vain is not, but where it fails alone', async () => {
    vi.useFakeTimers({ toFake: ['performance'] });
    const [[known], [other], [none]] = [await models(), await models(), await models()];
    const { p, attachTo } = numbers(
      (m) => (m === other ? 'unknown' : undefined),
      (m) => m !== none,
    );
    const isToAttach = (...of: Model[]) => CustomModelProperty.isToAttach(p, of);
    expect([isToAttach(known, other), isToAttach(none), isToAttach()]).toEqual([true, false, false]);
    await attachTo(known, other);
    expect([isToAttach(known, other), isToAttach(known, none), isToAttach(other)]).toEqual([false, false, true]);
    vi.advanceTimersByTime(61_000);
    expect(isToAttach(known, other)).toBe(true);
  });

  it.each([undefined, '', 0, null])(
    'a value of %j that is no failure: asked for once, nothing to read then',
    async (value) => {
      const of = await models();
      const asked: Model[] = [];
      const p = CustomModelProperty.createProvider({
        ...provider('per-model', []),
        type: 'per-model',
        getParams: () => ({ tag: PD.Text('') }),
        obtain: async (_ctx, model) => {
          asked.push(model);
          return { value: value as unknown };
        },
      });
      expect(CustomModelProperty.isToAttach(p, of)).toBe(true);
      await CustomModelProperty.attachToModels(ctx, p, of);
      expect(CustomModelProperty.isToAttach(p, of)).toBe(false);
      expect(asked).toEqual(of);
      // one that is there is not read again, one that is not is where no model has any
      await CustomModelProperty.attachToModels(ctx, p, of);
      expect(asked).toHaveLength(value === undefined ? 4 : 2);
    },
  );

  it('what two reads at once asked for in vain is not asked for again by either', async () => {
    const [[known], [one], [two]] = [await models(), await models(), await models()];
    const { asked, attachTo } = numbers((m) => (m === known ? undefined : 'unknown'));
    await Promise.all([attachTo(known, one), attachTo(known, two)]);
    asked.length = 0;
    await attachTo(known, one, two);
    expect(asked).toEqual([]);
  });

  it('a model that fails beside another of its file: asked for once, not for each frame that moves it', async () => {
    const [first, second] = await models();
    const { p, asked, attachTo } = numbers((m) => (Model.getNumInFile(m) === 2 ? 'not in it' : undefined));
    const frames = framesOf(second);
    for (const frame of frames) await attachTo(first, frame);
    expect(asked).toEqual([first, frames[0]]);
    // alone it fails
    expect(CustomModelProperty.isToAttach(p, [frames[1]])).toBe(true);
    await expect(attachTo(frames[1])).rejects.toThrow('not in it');
  });

  it('asks for a file once: not for each of its models, nor again beside one that has values', async () => {
    const [known, unknown, other] = [await models(), await models(), await models()];
    const { asked, attachTo } = numbers((m) => (known.includes(m) ? undefined : 'unknown'));
    // alone it fails each time
    for (const _ of [0, 1]) await expect(attachTo(...unknown)).rejects.toThrow('unknown');
    expect(asked).toEqual([unknown[0], unknown[0]]);
    asked.length = 0;
    await attachTo(...unknown, ...other, ...known);
    expect(asked).toEqual([other[0], ...known]);
    await attachTo(...unknown, ...other, ...known);
    await attachTo(known[0], unknown[1], other[1]);
    expect(asked).toHaveLength(3);
    await expect(attachTo(unknown[1])).rejects.toThrow('unknown');
    expect(asked).toHaveLength(4);
  });

  it.each([
    ['gave no value', undefined],
    ['failed', 'no tag'],
  ])('one that %s is asked for with other props at once', async (_, why) => {
    const [[known], [other]] = [await models(), await models()];
    const p = CustomModelProperty.createProvider({
      ...provider('per-model', []),
      type: 'per-model',
      getParams: () => ({ tag: PD.Text('') }),
      obtain: async (_ctx, model, props) => {
        if (model === other && !props.tag && why) throw new Error(why);
        return { value: model === known ? 'known' : props.tag || undefined };
      },
    });
    const of = [known, other];
    await CustomModelProperty.attachToModels(ctx, p, of);
    expect([CustomModelProperty.isToAttach(p, of), p.get(other).value]).toEqual([false, undefined]);
    p.set(other, { tag: 'x' });
    expect(CustomModelProperty.isToAttach(p, of)).toBe(true);
    await CustomModelProperty.attachToModels(ctx, p, of);
    expect(p.get(other).value).toBe('x');
  });

  it('two of a file that fails, with other props each: asked for once each, not in turns', async () => {
    const [[known], [one, two]] = [await models(), await models()];
    const { p, asked, attachTo } = numbers((m) => (m === known ? undefined : 'unknown'));
    p.set(one, { tag: 'x' });
    for (let i = 0; i < 4; i++) await attachTo(known, one, two);
    expect(asked).toEqual([known, one, two]);
    expect(CustomModelProperty.isToAttach(p, [known, one, two])).toBe(false);
  });

  it('one that failed, beside another or alone, and then gives no value: nothing to read then', async () => {
    const [first, second] = await models();
    const answers = ['first', new Error('no'), undefined, new Error('no'), undefined];
    const p = CustomModelProperty.createProvider({
      ...provider('per-model', []),
      type: 'per-model',
      getParams: () => ({ tag: PD.Text('') }),
      obtain: async () => {
        const value = answers.shift();
        if (value instanceof Error) throw value;
        return { value };
      },
    });
    await CustomModelProperty.attachToModels(ctx, p, [first, second]);
    expect(CustomModelProperty.isToAttach(p, [second])).toBe(true);
    await CustomModelProperty.attachToModels(ctx, p, [second]);
    expect(CustomModelProperty.isToAttach(p, [second])).toBe(false);
    const [[other]] = [await models()];
    await expect(CustomModelProperty.attachToModels(ctx, p, [other])).rejects.toThrow('no');
    expect(CustomModelProperty.isToAttach(p, [other])).toBe(true);
    await CustomModelProperty.attachToModels(ctx, p, [other]);
    expect(CustomModelProperty.isToAttach(p, [other])).toBe(false);
    expect(answers).toEqual([]);
  });

  it('ends with an abort, whatever was read before', async () => {
    const aborted = Task.Aborted('stopped');
    expect(await attach('a', aborted)).toMatchObject({ error: aborted });
    expect(await attach(aborted, 'b')).toMatchObject({ error: aborted, asked: [0] });
  });
});
