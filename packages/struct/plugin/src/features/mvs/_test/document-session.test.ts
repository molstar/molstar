/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { Bcif, Crn, mvsj } from '../../../_test/cued-assets.js';
import { Blue, type DocumentPlugin, documentPlugin, edited, part, Red, structure } from './document-kit.js';

// A session's cells and records under an app's document (`@molstar/mvs` › load.md §7, Trust): it may be anybody's.

let d: DocumentPlugin;
afterEach(() => d?.p.dispose());
const make = async (file: string[] = []) => {
  await d?.p.dispose();
  d = await documentPlugin({ run: ['files.test', 'secret.test'], file });
};
const doc = (color = 'red') => mvsj(structure(Crn, [part(1, color)]));
/** Of a host no file may read. */
const Secret = 'https://secret.test/1cbs_full.bcif';
/** A session of the document, saved by another plugin. */
const saved = async (more?: () => Promise<unknown>) => {
  await make(['files.test']);
  await d.say(doc());
  await more?.();
  return d.save();
};
const statuses = () => [...d.data.cells.values()].map((c) => c.status);

describe("a stranger's session under a document", () => {
  it('its address is never read as the app', async () => {
    const two = mvsj(structure(Crn, [part(1)]), structure(Bcif, [part(2)]));
    const session = new TextDecoder().decode(await saved(() => d.say(two))).replaceAll(Bcif, Secret);
    await make(['files.test']);
    const opened = await d.p.commands.run('session.open', { data: new TextEncoder().encode(session) });
    expect(opened.message).toMatch(/^Opened without 1cbs_full\.bcif \(/);
    const { issues } = await d.say(doc());
    expect(d.urls()).not.toContain(Secret);
    expect([issues, d.colors(), new Set(statuses())]).toEqual([[], [Red], new Set(['ok'])]);
  });

  it('nor by a cell of another kind that says it is the document’s', async () => {
    let done = false;
    const session = edited(
      await saved(() => d.say(mvsj(structure(Crn, [part(1)]), structure(Bcif, [part(2)])))),
      (n) => {
        if (n.kind !== 'download' || done) return;
        done = true;
        n.kind = 'download-blob';
        n.params = {
          sources: [{ id: 'a', url: Secret, isBinary: false, canFail: true }],
          maxConcurrency: 1,
          'cell:tags': ['x'],
        };
      },
    );
    await make(['files.test']);
    await d.run('session.open', { data: session });
    await d.say(doc());
    expect(d.urls()).not.toContain(Secret);
    expect(d.colors()).toEqual([Red]);
  });

  it('nor by one it put beneath', async () => {
    const session = edited(await saved(), (n) => {
      if (n.kind !== 'download' || n.params?.url === Secret) return;
      const own = { kind: 'download', id: 'theirs', params: { url: Secret, isBinary: true } };
      n.children = [...(n.children ?? []), own];
    });
    await make(['files.test']);
    await d.run('session.open', { data: session });
    await d.say(doc(), { retry: true });
    expect(d.urls()).not.toContain(Secret);
  });

  it('what a person changed in it stays, and nothing of the same is built again', async () => {
    const session = await saved(() => d.set('colorTheme.params.value', Blue));
    await make(['files.test']);
    await d.run('session.open', { data: session });
    const before = d.cells('structure-from-model')[0].obj;
    await d.say(doc());
    expect(d.colors()).toEqual([Blue]);
    expect(d.cells('structure-from-model')[0].obj).toBe(before);
  });

  it('a record that has not its shape is none', async () => {
    for (const said of [{}, { nodes: [], cells: [[1]] }, { items: { color: {} } }, 7]) {
      const session = edited(await saved(), (n) => {
        if (n.kind.endsWith('document-said')) n.params = { ...n.params, said };
      });
      await make(['files.test']);
      await d.attach();
      await d.run('session.open', { data: session });
      expect(await d.say(doc('blue'))).toMatchObject({ issues: [] });
      expect(d.colors()).toEqual([Blue]);
    }
  });
});

describe('a session that could not read a file', () => {
  it('the document has it again with the next update', async () => {
    const two = mvsj(structure(Crn, [part(1)]), structure(Bcif, [part(2)]));
    await make(['files.test']);
    await d.say(two);
    const session = await d.save();
    await make(['files.test']);
    d.assets.cue = (url) => (url === Bcif ? 'fail' : 'answer');
    await d.run('session.open', { data: session });
    expect(statuses()).toContain('error');
    d.assets.cue = () => 'answer';
    expect(await d.say(two)).toMatchObject({ changed: true, issues: [] });
    expect([d.colors(), new Set(statuses())]).toEqual([[Red, Red], new Set(['ok'])]);
  });

  it('nor is a group that opened one with a failed cell taken back for it, a parent of the cell edited in it', async () => {
    const session = edited(await saved(), (n) => {
      if (n.kind !== 'structure-component') return;
      n.params!.type = { name: 'expression', params: { head: { name: 'no.such.symbol' }, args: [] } };
    });
    await make(['files.test']);
    const r = await d.p.commands.group('Open and edit', async ({ run }) => {
      await run('session.open', { data: session });
      const { ref } = d.cells('structure-from-model')[0].transform;
      await run('state.update', { ref, path: 'type.params.dynamicBonds', params: true as never });
    });
    expect(r).toMatchObject({ ok: true });
    expect(d.cells('structure-component').map((c) => c.status)).toEqual(['error']);
    expect(d.cells('structure-from-model')[0].transform.params).toMatchObject({
      type: { params: { dynamicBonds: true } },
    });
  });

  it('one of which nothing could be made says so, and opens nothing', async () => {
    const session = await saved();
    await make();
    await expect(d.run('session.open', { data: session })).rejects.toThrow('Nothing in the session could be made');
    expect(d.data.cells.size).toBe(1);
  });

  it('what a person had removed before it was saved stays away', async () => {
    const session = await saved(async () => {
      const [c] = d.cells('structure-component');
      await d.run('state.remove', { ref: c.transform.ref });
    });
    await make(['files.test']);
    await d.run('session.open', { data: session });
    await d.say(doc());
    expect(d.colors()).toEqual([]);
  });
});
