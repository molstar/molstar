/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `kinemage.*` commands' types (plugin › Commands › Typed): a probe per typed path, a `@ts-expect-error` on a
// wrong call; checked by the full type check (`pnpm check:types:full`), never run.

import type { StructPlugin } from '@molstar/struct-plugin';
import '../struct/types.js';

export async function probes(plugin: StructPlugin) {
  const listed = await plugin.commands.run('kinemage.list', {});
  if (listed.ok) void listed.value?.kinemages[0]?.frames[0]?.current.toFixed();
  const went = await plugin.api.kinemage.goToView({ view: 'Overview' });
  if (went.ok) void went.value?.name.length;
  // @ts-expect-error: a view is named
  await plugin.api.kinemage.goToView({});
  const next = await plugin.api.kinemage.nextFrame({ sequence: '2animate' });
  if (next.ok) void next.value?.frame.length;
  // @ts-expect-error: no such sequence
  await plugin.api.kinemage.previousFrame({ sequence: '3animate' });
  await plugin.api.kinemage.setFrame({ frame: 'CA trace', kinemage: '1' });
  // @ts-expect-error: a frame is named by text
  await plugin.api.kinemage.setFrame({ frame: 2 });
  await plugin.api.kinemage.setMaster({ name: 'sidechain', on: false });
  // @ts-expect-error: `on`, not `visible`
  await plugin.api.kinemage.setMaster({ name: 'sidechain', visible: false });
  await plugin.api.kinemage.setGroup({ name: '1crn:mainchain', visible: true });
  // @ts-expect-error: `visible` is a boolean
  await plugin.commands.run('kinemage.set-group', { name: 'SG dots', visible: 'no' });
}
