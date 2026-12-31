/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import { until } from '@molstar/test-harness/wait';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { Patience, Quiet, StoryReader, type StorySource } from '../reader.js';
import { testStoryPlugin, Gone, Here, story, web } from './kit.js';

// The app's composition and its reading of a story, with no page and no canvas.

const Address = 'https://stories.example.org/s.mvsj';
const Three = story('How it binds', [
  { key: 'intro', title: 'Intro', description: 'One' },
  { key: 'pocket', title: 'The pocket', description: 'Two' },
  { title: 'The end', description: 'Three' },
]);

let plugin: StructPlugin | undefined;
let reader: StoryReader | undefined;
afterEach(async () => {
  vi.useRealTimers();
  reader?.dispose();
  await plugin?.dispose();
  plugin = reader = undefined;
});

/** The address's step, as the page's own is. */
function addressStep(at?: string) {
  const named = new State<string | undefined>(at);
  const shown: string[] = [];
  const show = (key: string) => {
    if (named.value === key) return;
    shown.push(key);
    named.set(key);
  };
  return { named, shown, show, stop: () => {} };
}

async function read(
  source: StorySource,
  at: Record<string, string> = {},
  step?: ReturnType<typeof addressStep>,
  answers?: () => Promise<void>,
) {
  const net = web(at, answers);
  plugin = await testStoryPlugin(net.assets);
  reader = new StoryReader(plugin, { source, ...(step ? { step } : {}) });
  return { ...net, reader, plugin };
}
const at = () => reader!.told.value?.steps[reader!.told.value.index]?.title;

describe('a session saved from the viewer', () => {
  const Saved = 'https://stories.example.org/s.molsj';
  const saved = (steps: readonly string[]) =>
    JSON.stringify({
      kind: 'session',
      params: { version: '1.0.0', title: 'From the viewer' },
      children: [
        { kind: 'data' },
        { kind: 'view', params: steps.length ? { current: steps.at(-1) } : {} },
        {
          kind: 'snapshots',
          children: steps.map((id) => ({ kind: 'step', id, params: { title: `The ${id}`, include: ['camera'] } })),
        },
      ],
    });

  it('tells its steps from the first, or from the one the address names', async () => {
    const { reader } = await read({ url: Saved }, { [Saved]: saved(['start', 'end']) });
    await reader.open();
    expect(reader.opening.value).toMatchObject({ kind: 'open' });
    expect(reader.told.value).toMatchObject({ title: 'From the viewer', index: 0 });
    reader.go(1);
    await until(() => at() === 'The end');
    reader.dispose();
    await plugin?.dispose();
    const other = await read({ url: Saved }, { [Saved]: saved(['start', 'end']) }, addressStep('end'));
    await other.reader.open();
    expect(at()).toBe('The end');
  });

  it('one with no steps, and one that is not there, say so', async () => {
    const { reader } = await read({ url: Saved }, { [Saved]: saved([]) });
    await reader.open();
    expect(reader.opening.value).toMatchObject({ kind: 'failed', why: expect.stringContaining('no steps') });
    reader.dispose();
    await plugin?.dispose();
    const gone = await read({ url: Gone.replace(/\.\w+$/, '.molsj') });
    await gone.reader.open();
    expect(gone.reader.opening.value).toMatchObject({ kind: 'failed' });
  });
});

describe('a story', () => {
  it('opens from its address, goes through its steps and stops at its ends', async () => {
    const { reader, plugin } = await read({ url: Address }, { [Address]: Three });
    await reader.open();
    expect(reader.opening.value).toMatchObject({ kind: 'open' });
    expect(reader.told.value).toMatchObject({ title: 'How it binds', index: 0, isComing: false });
    expect(await (reader.opening.value as { file: () => File }).file().text()).toBe(Three);
    reader.go(-1);
    reader.go(1);
    await until(() => at() === 'The pocket');
    reader.go(1);
    await until(() => at() === 'The end');
    reader.go(1);
    await plugin.settle({ frames: false });
    expect(at()).toBe('The end');
    // (the choice to go round)
    reader.go(1, true);
    await until(() => at() === 'Intro');
  });

  it('is told before its scene is there', async () => {
    let answer = () => {};
    const held = new Promise<void>((r) => (answer = r));
    const { reader } = await read({ data: Three }, {}, addressStep('pocket'), () => held);
    const opened = reader.open();
    await until(() => !!reader.told.value);
    expect(reader.told.value).toMatchObject({ title: 'How it binds', index: 1, isComing: true });
    expect(reader.opening.value.kind).toBe('opening');
    reader.go(1);
    answer();
    await opened;
    expect(reader.told.value).toMatchObject({ index: 1, isComing: false });
  });

  it('starts at the step of the address, says the one shown there, and follows it', async () => {
    const step = addressStep('pocket');
    const { reader, plugin } = await read({ data: Three }, {}, step);
    await reader.open();
    expect(at()).toBe('The pocket');
    reader.go(1);
    await until(() => step.shown.length > 0);
    expect(step.shown).toEqual([reader.told.value!.steps[2].key]);
    step.named.set('intro');
    await until(() => at() === 'Intro');
    step.named.set('no such step');
    await plugin.settle({ frames: false });
    expect(at()).toBe('Intro');
  });

  it('leaves the address as it was given until the reader goes on', async () => {
    const step = addressStep();
    const { reader } = await read({ data: Three }, {}, step);
    await reader.open();
    expect(step.shown).toEqual([]);
    reader.go(1);
    await until(() => step.shown.length > 0);
    reader.go(-1);
    await until(() => step.shown.length > 1);
    expect(step.shown).toEqual(['pocket', 'intro']);
  });
});

describe('what goes wrong', () => {
  it('no document there: why, and the next try reads it', async () => {
    const { reader, served } = await read({ url: Address });
    await reader.open();
    expect(reader.opening.value.kind).toBe('failed');
    expect((reader.opening.value as { why: string }).why).toMatch(/^[A-Z].*\.$/);
    expect(reader.told.value).toBeUndefined();
    served[Address] = Three;
    await reader.open();
    expect(reader.opening.value.kind).toBe('open');
  });

  it('a file of a step is gone: the story is told, a line says which; read again, at that step', async () => {
    const data = story('S', [
      { key: 'a', title: 'A', description: 'One' },
      { key: 'b', title: 'B', description: 'Two', url: Gone },
    ]);
    const { reader, served } = await read({ data });
    await reader.open();
    expect(reader.trouble.value).toBeUndefined();
    reader.go(1);
    await until(() => !!reader.trouble.value);
    expect(at()).toBe('B');
    expect(reader.trouble.value).toContain('gone.bcif');
    served[Gone] = served[Here];
    await reader.open();
    expect(at()).toBe('B');
    expect(reader.trouble.value).toBeUndefined();
  });

  it('a first step without its file is told as any', async () => {
    const { reader } = await read({ data: story('S', [{ title: 'A', description: 'One', url: Gone }]) });
    await reader.open();
    expect(reader.opening.value.kind).toBe('open');
    expect(reader.told.value!.steps[0].description).toBe('One');
    expect(reader.trouble.value).toContain('gone.bcif');
  });

  it('a slow one says what it does after a while, may be stopped after a long one, and opens at the next try', async () => {
    let answer = () => {};
    let held = new Promise<void>((r) => (answer = r));
    const { reader } = await read({ url: Address }, { [Address]: Three }, undefined, () => held);
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    const opened = reader.open();
    await vi.advanceTimersByTimeAsync(Quiet - 50);
    expect(reader.busy.value).toBeUndefined();
    await vi.advanceTimersByTimeAsync(100);
    expect(reader.busy.value).toMatchObject({ canStop: false });
    await vi.advanceTimersByTimeAsync(Patience);
    expect(reader.busy.value).toMatchObject({ canStop: true });
    reader.stop();
    vi.useRealTimers();
    await opened;
    expect(reader.opening.value).toEqual({ kind: 'failed', why: 'It was stopped.' });
    held = Promise.resolve();
    answer();
    await reader.open();
    expect(reader.opening.value.kind).toBe('open');
  });
});
