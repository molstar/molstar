/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { LoadOnce } from '@molstar/ui/load-once';
import type { StructPlugin } from '@molstar/struct-plugin';
import { describe, expect, it } from 'vitest';
import { SceneCode } from '../views/scene/scene-code.js';

// The row kinds' code (viewer › Scene › Tree, Row code): one that did not load is said once over the tree, with a Retry.

describe('the rows’ code', () => {
  it('one that fails is said with a Retry; tried again it arrives, and nothing is said', async () => {
    const logged: string[] = [];
    const plugin = { models: { log: { write: (e: { text: string }) => logged.push(e.text) } } };
    const code = new SceneCode(plugin as unknown as StructPlugin);
    let fails = true;
    let asked = 0;
    const chunk = new LoadOnce(async () => {
      asked++;
      if (fails) throw new Error('404');
      return 'rows';
    });
    const arrived: string[] = [];
    await code.need(chunk, 'The density’s rows', (c) => arrived.push(c));
    expect(code.content.value).toMatchObject({ state: 'failed', message: 'The density’s rows could not load' });
    expect(logged).toEqual(['The density’s rows could not load: 404']);
    const other = new LoadOnce(() => Promise.reject(new Error('404')));
    await code.need(other, 'The volumes’ rows', () => {});
    expect(code.content.value).toMatchObject({ message: 'Parts of the scene could not load' });

    fails = false;
    const content = code.content.value!;
    const retry = content.state === 'failed' ? content.retry! : undefined;
    retry!.run!();
    // a second press while it tries asks for nothing more
    retry!.run!();
    await expect.poll(() => arrived).toEqual(['rows']);
    expect(asked).toBe(2);
    expect(code.content.value).toMatchObject({ message: 'The volumes’ rows could not load' });
    code.dispose();
  });

  it('a load that fails after the scene is gone says nothing and leaves no listener', async () => {
    const logged: string[] = [];
    const plugin = { models: { log: { write: (e: { text: string }) => logged.push(e.text) } } };
    const code = new SceneCode(plugin as unknown as StructPlugin);
    let fail = (_: Error) => {};
    let fails = true;
    const chunk = new LoadOnce(() => (fails ? new Promise<string>((_, r) => (fail = r)) : Promise.resolve('rows')));
    const arrived: string[] = [];
    const asked = code.need(chunk, 'The rows', (c) => arrived.push(c));
    code.dispose();
    fail(new Error('404'));
    await asked;
    expect(code.content.value).toBeUndefined();
    expect(logged).toEqual([]);
    // another scene asks again: this one hears nothing of it
    fails = false;
    await chunk.load();
    expect(arrived).toEqual([]);
  });

  it('a load that comes after the scene is gone reaches no rows', async () => {
    const code = new SceneCode({} as StructPlugin);
    const arrived: string[] = [];
    const asked = code.need(new LoadOnce(async () => 'rows'), 'The rows', (c) => arrived.push(c));
    code.dispose();
    await asked;
    expect(arrived).toEqual([]);
  });
});
