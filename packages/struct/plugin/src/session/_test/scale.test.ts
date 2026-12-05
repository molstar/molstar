/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { CreateGroup } from '@molstar/plugin/state/transforms/misc/group';
import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { describe, expect } from 'vitest';
import type { SceneTestPlugin } from '../../models/_test/scene-fixture.js';
import type { SavedFile, SessionOpenReport } from '../index.js';
import { readSession, translateV5 } from '../io.js';
import { builtInTransformers } from '../transformers.js';
import { sessionTestPlugin } from './fixture.js';

// The session at size (plugin › Performance): a session of 2,000 cells and 20 steps opens within 2 s, and saves and
// translates (from v5) within it; the quick lane runs 200 cells and 3 steps, unbounded.
const BudgetMs = 2000;

async function generated(p: SceneTestPlugin, groups: number, each: number, steps: number) {
  const engine = p.engine;
  const b = engine.state.data.build();
  for (let i = 0; i < groups; i++) {
    const g = b.toRoot().apply(CreateGroup, { label: `group ${i}` }, { ref: `g${i}` });
    for (let j = 0; j < each - 1; j++) g.apply(CreateGroup, { label: `group ${i}.${j}`, description: 'x' });
  }
  await engine.runTask(engine.state.data.updateTree(b, { doNotLogTiming: true }));
  const v5: object[] = [];
  for (let s = 0; s < steps; s++) {
    await p.run('snapshot.add', { title: `step ${s}`, include: ['data'] });
    v5.push({
      timestamp: s,
      snapshot: engine.state.getSnapshot({ camera: false, canvas3d: false, canvas3dContext: false }),
    });
    const u = engine.state.data
      .build()
      .to(`g${s % groups}`)
      .update({ label: `changed ${s}` });
    await engine.runTask(engine.state.data.updateTree(u, { doNotLogTiming: true }));
  }
  return { entries: v5 };
}

describe('the session at size', () => {
  itWithin(
    'a session of 2,000 cells and 20 steps saves, opens and translates within 2 s each',
    async (within) => {
      const bounded = isBounded(within);
      const [groups, each, steps] = bounded ? [40, 50, 20] : [10, 20, 3];
      const a = await sessionTestPlugin();
      const b = await sessionTestPlugin();
      try {
        const v5 = await generated(a, groups, each, steps);
        expect(a.engine.state.data.cells.size).toBe(groups * each + 1);
        const t0 = performance.now();
        const file = await within(BudgetMs, async () => (await a.run<SavedFile>('session.save')).data!);
        const saveMs = performance.now() - t0;
        const t1 = performance.now();
        const report = await within(
          BudgetMs,
          async () =>
            (await b.run<SessionOpenReport>('session.open', { file: { name: file.name, bytes: file.bytes } })).data!,
        );
        const openMs = performance.now() - t1;
        expect(report).toMatchObject({ opened: true, cells: groups * each, placeholders: 0 });
        expect(b.models.snapshots.steps.value.length).toBe(steps);
        expect(b.models.snapshots.steps.value.every((s) => s.form === 'patch')).toBe(true);
        const t2 = performance.now();
        const t = within(BudgetMs, () =>
          translateV5(v5, { transformers: new Set(builtInTransformers().map((x) => x.id)) }),
        );
        const translateMs = performance.now() - t2;
        expect(t.issues.filter((i) => i.code !== 'struct.session.v5.dropped')).toEqual([]);
        // every step a patch over the base: a file that grows with what changes, not with the steps
        const read = await readSession(file.bytes, b.plugin.config);
        if ('refused' in read) throw read.refused;
        process.stdout.write(
          `session of ${groups * each} cells, ${steps} steps: ${(file.bytes.byteLength / 1024).toFixed(0)} kB; save ${saveMs.toFixed(0)} ms, open ${openMs.toFixed(0)} ms, translate ${translateMs.toFixed(0)} ms\n`,
        );
      } finally {
        await a.dispose();
        await b.dispose();
      }
    },
    120_000,
  );
});
