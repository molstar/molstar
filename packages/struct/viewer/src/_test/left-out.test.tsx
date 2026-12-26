/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { expect, it } from 'vitest';
import { loadSequenceBand, mountSequenceBand } from '../views/sequence/sequence-band.js';
import { load1cbs, microtasks } from './fixture.js';

// A track the band could not draw, said in the band with its Retry (viewer › Sequence, Left out).

it('a track that could not be read is said in the band; Retry reads it, and the row goes', async () => {
  await loadSequenceBand();
  let online = false;
  const track = {
    id: 'test.track',
    label: 'Test track',
    prepare: async () => {
      if (!online) throw new Error('offline');
    },
    layer: () => {
      if (!online) throw new Error('no data');
      return { values: () => 7 };
    },
  };
  const plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [{ id: 'test-tracks', title: 'Test tracks', sequenceTracks: [track] }],
  });
  const el = document.body.appendChild(document.createElement('div'));
  const band = mountSequenceBand(plugin, el);
  await load1cbs(plugin);
  const settled = async () => {
    await plugin.settle();
    await microtasks();
  };
  await settled();
  const row = () => el.querySelector<HTMLElement>('[data-struct-sequence-left-out]')!;
  expect(row().hidden).toBe(true);
  await plugin.commands.run('sequence.set-tracks', { tracks: ['letters', 'test.track'] });
  await settled();
  expect(row().hidden).toBe(false);
  expect(row().textContent).toContain('The track "Test track" is left out: offline');
  // still offline: the row stays, one
  const retry = () => row().querySelector<HTMLButtonElement>('button')!;
  expect(retry().textContent).toContain('Retry');
  retry().click();
  await settled();
  expect(row().querySelectorAll('[data-left-out-track]').length).toBe(1);
  online = true;
  retry().click();
  await settled();
  await expect.poll(() => row().hidden).toBe(true);
  expect(plugin.models.sequence.leftOut.value).toEqual([]);
  // taken out of the band, it is not left out of it
  online = false;
  await plugin.commands.run('sequence.set-tracks', { tracks: ['letters'] });
  await settled();
  expect(row().childElementCount).toBe(0);
  band.dispose();
  await plugin.dispose();
  expect(el.childElementCount).toBe(0);
});
