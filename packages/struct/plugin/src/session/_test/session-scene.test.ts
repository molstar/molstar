/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { expect, it } from 'vitest';
import type { SceneHost } from '../../scene-spec.js';
import { SavedSession, sessionIssues } from '../../session-scene.js';

// A session shown in a page: what it could not make is said with a code (plugin › Session).

it('names each thing that is not there; the rest that the open noted is a hint', () => {
  const [missing, noted] = sessionIssues({
    missing: [{ what: 'Map', why: 'no reader' }],
    issues: [{ code: 'x', message: 'y' }],
  } as unknown as Parameters<typeof sessionIssues>[0]);
  expect(missing).toMatchObject({ code: 'struct.session.not-restored', message: 'Map is not shown: no reader' });
  expect(missing.isHint).toBeUndefined();
  expect(noted).toMatchObject({ code: 'x', isHint: true });
});

it('an open that failed with no code of its own still has one', async () => {
  const run = async () => ({ ok: false, message: 'gone' });
  const host = { plugin: async () => ({ commands: { run } }), origin: 'host' } as unknown as SceneHost;
  const scene = SavedSession.open(host);
  const shown = await scene.show([{ session: 'a.molsx' }], {} as Parameters<typeof scene.show>[1]);
  expect(shown.issues[0]).toMatchObject({ code: 'struct.session.failed', message: 'gone' });
});
