/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../../models/_test/scene-fixture.js';
import type { SavedFile } from '../types.js';

// v5's Save options beyond the levels (plugin › Session): the thumbnail (v5's image, a PNG data URL the caller made)
// and the step's duration (durationInMs), in the session's root and read back by an open.

let p: SceneTestPlugin;
beforeAll(async () => {
  p = await sceneTestPlugin();
  await load1cbs(p.engine);
});
afterAll(() => p.dispose());

const root = (f: SavedFile) => JSON.parse(new TextDecoder().decode(f.bytes)) as { params: Record<string, unknown> };
const png = 'data:image/png;base64,iVBORw0KGgo=';

describe("session.save: v5's image and durationInMs", () => {
  it('in the root: the thumbnail and the duration; the file opens again', async () => {
    const r = await p.run<SavedFile>('session.save', { form: 'tree', thumbnail: png, durationMs: 2500 });
    expect(root(r.data!).params).toMatchObject({ thumbnail: png, 'duration-ms': 2500 });
    // an archive (it holds the loaded file) with them opens again: the language takes both
    const a = await p.run<SavedFile>('session.save', { form: 'archive', thumbnail: png, durationMs: 2500 });
    const opened = await p.run('session.open', { file: { name: a.data!.name, bytes: a.data!.bytes }, confirm: true });
    expect(opened.ok ?? true).toBe(true);
  });

  it('a thumbnail that is not a PNG data URL, or too large: invalid with the bound', async () => {
    await expect(p.run('session.save', { form: 'tree', thumbnail: 'https://example.org/x.png' })).rejects.toMatchObject(
      { code: 'struct.session.bad-thumbnail' },
    );
    await expect(
      p.run('session.save', { form: 'tree', thumbnail: `${png}${'A'.repeat(1_000_001)}` }),
    ).rejects.toMatchObject({ code: 'struct.session.bad-thumbnail' });
  });
});
