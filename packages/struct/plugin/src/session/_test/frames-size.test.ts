/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { afterEach, expect, it } from 'vitest';
import type { StructPluginInternals } from '../../plugin.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { testStructPlugin } from '../../testing.js';
import { framesSize } from '../steps.js';

let p: StructPluginInternals | undefined;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

const Fixtures = '../../../../mvs/runtime/src/_test/fixtures/';

// (plugin › Session › Archive: refused before it is written, so reckoned)
it('a story’s frames are reckoned as they are written', async () => {
  p = (await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
  })) as StructPluginInternals;
  const doc = JSON.parse(readFileSync(new URL(`${Fixtures}motm1.mvsj`, import.meta.url), 'utf8'));
  // (its frames alone: what they read is not there)
  const r = await p.api.data.loadMvs({ data: JSON.stringify(doc), partial: true });
  expect(r.ok, r.ok ? '' : r.message).toBe(true);
  const saved = await p.api.session.save({ form: 'tree' });
  if (!saved.ok) throw new Error(saved.message);
  const root = JSON.parse(new TextDecoder().decode((saved.value as { bytes: Uint8Array }).bytes));
  const steps = root.children.find((c: { kind: string }) => c.kind === 'snapshots').children;
  const written = steps.reduce((n: number, s: any) => n + JSON.stringify(s.params.transition?.frames ?? []).length, 0);
  const reckoned = framesSize(p.host.engine.managers.snapshot.state.entries.toArray());
  expect(written).toBeGreaterThan(1e6);
  expect(reckoned / written).toBeGreaterThan(0.97);
  expect(reckoned / written).toBeLessThan(1.03);
});
