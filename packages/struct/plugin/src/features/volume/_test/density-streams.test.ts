/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `models.density`'s edits (plugin › Volumes › Streaming): a channel field's send carries the channel's eye as the
// person last set it, so an opacity dragged right after Shown is unticked never turns the channel back on.

import { Transactions } from '@molstar/ui/commands/transactions';
import { describe, expect, it } from 'vitest';
import { DensityStreams } from '../density.js';
import type { StreamingState } from '../index.js';

const state: StreamingState = {
  structure: 's',
  offered: true,
  on: true,
  state: 'on',
  details: [],
  channels: [
    { name: '2fo-fc', label: '2Fo-Fc', on: true, level: 1.5, color: 0x3362b2, opacity: 0.3, wireframe: false },
  ],
};

describe('a density channel’s sends', () => {
  it('Shown unticked, then Opacity dragged at once: the opacity send keeps the channel off', async () => {
    const sent: object[] = [];
    const transactions = new Transactions({ endGesture: () => {} });
    const density = new DensityStreams(
      transactions,
      () =>
        ({
          run: (_id: string, args: object) => {
            sent.push(args);
            return Promise.resolve({ ok: true }) as never;
          },
        }) as never,
    );
    density._commit('s', state);
    const eye = density.edit('s', '2fo-fc', 'on');
    eye.update(false);
    void eye.commit();
    const opacity = density.edit('s', '2fo-fc', 'opacity');
    opacity.update(0.5);
    expect(sent).toEqual([
      { structure: 's', channels: { '2fo-fc': { on: false } } },
      { structure: 's', channels: { '2fo-fc': { on: false, opacity: 0.5 } } },
    ]);
    await opacity.commit();
  });
});
