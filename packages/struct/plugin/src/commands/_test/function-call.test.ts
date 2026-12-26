/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { expect, it } from 'vitest';
import { load1cbs, sceneFeatures, sceneTestPlugin } from '../../models/_test/scene-fixture.js';
import type { StructExtension } from '../../spec.js';

// A function called as part of a run (plugin › Commands › Runner, A function's call): the page's own plugin in it.

it('a function of the open run cannot run the page’s own plugin, which would wait for it', async () => {
  const got: { ok: boolean; detail?: { code?: string } }[] = [];
  let press: Promise<{ ok: boolean }> | undefined;
  const caller: StructExtension = {
    id: 'acme',
    title: 'Acme',
    commands: (ctx) => [
      {
        id: 'acme.call',
        title: 'Call',
        effect: 'commit',
        params: () => ({}),
        async run(_args, _c, signal) {
          await ctx.commands.group(
            'Call',
            async (group) => {
              await ctx.runs.calls(async () => {
                const { commands } = p.plugin;
                got.push(await commands.run('component.add', { target: 'ligand' }));
                // past its first await it cannot be told from a press: it waits, never refused
                press = commands.run('component.add', { target: 'water' });
              });
              got.push(await ctx.runs.calls(() => p.plugin.commands.group('Own', async () => {})));
              got.push(await ctx.runs.calls(() => group.run('component.add', { target: 'ligand' })));
            },
            undefined,
            { signal },
          );
          return {};
        },
      },
    ],
  };
  const p = await sceneTestPlugin({ features: [...sceneFeatures(), caller] });
  try {
    await load1cbs(p.engine);
    await p.settle();
    expect((await p.plugin.commands.run('acme.call' as never)).ok).toBe(true);
    expect(got.map((r) => r.ok)).toEqual([false, false, true]);
    for (const r of got.slice(0, 2)) expect(r.detail).toMatchObject({ code: 'struct.command.outer-run' });
    expect((await press!).ok).toBe(true);
  } finally {
    await p.dispose();
  }
});
