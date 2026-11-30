/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The overlay in the read path (plugin › Models › Overlay): with one key open and three readers following, an update
// copies only the records on the key's path (the map, the structure's state, its channel list, the one channel: a
// small constant); with no key open, a read model returns its committed value as it is (nothing per read). By hand,
// never in CI: `pnpm -C packages/struct/plugin test:perf`.

import { derive } from '@molstar/core/reactive';
import { quickCase } from '@molstar/test-harness/quick';
import { Transactions } from '@molstar/ui/commands/transactions';
import { expect, it } from 'vitest';
import { DensityStreams } from '../../features/volume/density.js';
import type { StreamingChannel, StreamingState } from '../../features/volume/index.js';

const channel = (name: string): StreamingChannel => ({
  name,
  label: name,
  on: true,
  level: 1.5,
  color: 0x3362b2,
  opacity: 0.3,
  wireframe: false,
});
const state: StreamingState = {
  structure: 's',
  offered: true,
  on: true,
  state: 'on',
  details: [],
  channels: [channel('2fo-fc'), channel('fo-fc(+ve)'), channel('fo-fc(-ve)')],
};
/** The values a drag goes through, made once (a step's own numbers allocate nothing). */
const Values = Array.from({ length: 100 }, (_, i) => 0.3 + i / 1000);

let told = 0;
function setup() {
  const transactions = new Transactions({ endGesture: () => {} });
  const density = new DensityStreams(transactions, () => ({ run: () => new Promise(() => {}) }) as never);
  density._commit('s', state);
  // three readers that never heard of transactions: a channel's opacity, another's, the structure's state
  derive(density.state, (m) => m.get('s')?.channels[0].opacity).listen(() => told++);
  derive(density.state, (m) => m.get('s')?.channels[1].opacity).listen(() => told++);
  density.stream('s').listen(() => told++);
  return { transactions, density };
}

it('an update with one key open: the records on its path', ({ task }) => {
  const { density } = setup();
  const tx = density.edit('s', '2fo-fc', 'opacity');
  quickCase(task, 'struct-plugin overlay: density update', (i) => tx.update(Values[i % 100]));
  expect(told).toBeGreaterThan(0);
});

it('a read with no key open: the committed value as it is', ({ task }) => {
  const { density } = setup();
  const reader = density.stream('s');
  let seen = 0;
  quickCase(task, 'struct-plugin overlay: idle read', () => {
    if (density.state.value.size && reader.value) seen++;
  });
  expect(seen).toBeGreaterThan(0);
});

it('a read of a structure’s stream as `volume.get-streaming` does it: `stream(s).value`', ({ task }) => {
  const { density } = setup();
  let seen = 0;
  quickCase(task, 'struct-plugin overlay: stream read', () => {
    if (density.stream('s').value) seen++;
  });
  expect(seen).toBeGreaterThan(0);
});
