/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeAll, describe, expect, it } from 'vitest';
import type { StructPlugin, StructPluginInternals } from '../../plugin.js';
import type { SavedFile, SessionOpenReport } from '../../session/types.js';
import { testStructPlugin } from '../../testing.js';
import { standIn, standLog, standMarker, standStub } from './stand-in.js';

// plugin › Session › Extensions (EC-140, EC-160): an extension's session kinds and v5 translators join the language
// while it is active; a session naming a lazy owner's kind (or v5 transformer) loads it first; a kind with no owner is
// a placeholder.

const plugins: StructPlugin[] = [];
afterEach(async () => {
  for (const p of plugins.splice(0)) await p.dispose();
});
beforeAll(async () => {
  await import('../../models/run-task.js');
});

async function make(options: Parameters<typeof testStructPlugin>[0] = {}) {
  const p = await testStructPlugin(options);
  plugins.push(p);
  return p;
}

/** A session holding one stand-in marker, saved by a plugin with the stand-in composed. */
async function savedMarker(): Promise<Uint8Array> {
  const p = await make({ extensions: [standIn(standLog())] });
  const engine = (p as StructPluginInternals).host.engine;
  await engine.build().toRoot().apply(standMarker(), { note: 'kept' }).commit();
  const r = await p.commands.run('session.save', { form: 'tree' });
  expect(r.ok).toBe(true);
  return (r.value as SavedFile).bytes;
}

const v5File = (note: string) =>
  JSON.stringify({
    data: {
      tree: {
        transforms: [
          { parent: '-=root=-', transformer: 'build-in.root', params: {}, ref: '-=root=-', version: '' },
          { parent: '-=root=-', transformer: 'stand-v5.marker', params: { note }, ref: 'm', version: '' },
        ],
      },
    },
  });

const markerNotes = (p: StructPlugin) =>
  [...(p as StructPluginInternals).host.engine.state.data.cells.values()]
    .filter((c) => c.transform.transformer === standMarker())
    .map((c) => c.obj?.data);

describe('session kinds and v5 translators per extension', () => {
  it('an eager extension’s kind round-trips: saved as its kind, opened again as its cell', async () => {
    const bytes = await savedMarker();
    expect(new TextDecoder().decode(bytes)).toContain('"stand:marker"');
    const p = await make({ extensions: [standIn(standLog())] });
    const r = await p.commands.run('session.open', { data: bytes });
    expect(r.ok && (r.value as SessionOpenReport)).toMatchObject({ opened: true, placeholders: 0 });
    expect(markerNotes(p)).toEqual(['kept']);
  });

  it('EC-140: a session naming a lazy owner’s kind loads that owner first, then opens whole', async () => {
    const bytes = await savedMarker();
    const log = standLog();
    let loads = 0;
    const p = await make({
      extensions: [
        standStub(async () => {
          loads++;
          return standIn(log);
        }),
      ],
    });
    const r = await p.commands.run('session.open', { data: bytes });
    expect(loads).toBe(1);
    expect(r.ok && (r.value as SessionOpenReport)).toMatchObject({ opened: true, placeholders: 0 });
    expect(p.extensions.list.value[0].state).toBe('loaded');
    expect(markerNotes(p)).toEqual(['kept']);
  });

  it('EC-140, EC-142: a kind no composed owner declares is a placeholder (here the only node: nothing made); its owner failing to load is the same', async () => {
    const bytes = await savedMarker();
    const none = await make();
    const r = await none.commands.run('session.open', { data: bytes });
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.session.nothing-made' } });
    if (!r.ok) expect(r.message).toContain('"stand:marker" is not in this composition');
    const failing = await make({ extensions: [standStub(() => Promise.reject(new Error('offline')))] });
    const f = await failing.commands.run('session.open', { data: bytes });
    expect(f).toMatchObject({ ok: false, detail: { code: 'struct.session.nothing-made' } });
    expect(failing.issues.value.map((i) => i.code)).toContain('struct.extension.failed');
  });

  it('EC-160: a v5 file naming a lazy owner’s transformer loads it first and translates with its translator', async () => {
    const p = await make({ extensions: [standStub(async () => standIn(standLog()))] });
    const r = await p.commands.run('session.open', { data: v5File('from v5') });
    expect(r.ok && (r.value as SessionOpenReport)).toMatchObject({ opened: true, placeholders: 0 });
    expect(markerNotes(p)).toEqual(['from v5']);
    expect(p.issues.value.map((i) => i.code)).not.toContain('struct.session.v5.unknown-transformer');
  });

  it('EC-160: without the extension its v5 cells are dropped, said once', async () => {
    const p = await make();
    const r = await p.commands.run('session.open', { data: v5File('lost') });
    expect(r.ok && (r.value as SessionOpenReport)).toMatchObject({ cells: 0 });
    expect(p.issues.value.map((i) => i.code)).toContain('struct.session.v5.unknown-transformer');
    expect(markerNotes(p)).toEqual([]);
  });

  it('a mounted extension’s kinds join the language and leave with it', async () => {
    const bytes = await savedMarker();
    const p = await make();
    const remove = await p.extensions.mount(standIn(standLog()));
    const r = await p.commands.run('session.open', { data: bytes });
    expect(r.ok && (r.value as SessionOpenReport)).toMatchObject({ placeholders: 0 });
    await p.commands.run('session.clear', { confirm: true });
    await remove();
    const again = await p.commands.run('session.open', { data: bytes });
    expect(again).toMatchObject({ ok: false, detail: { code: 'struct.session.nothing-made' } });
  });

  it('a session refused by its version loads no lazy chunk', async () => {
    const text = new TextDecoder().decode(await savedMarker()).replace(/"version":"[^"]*"/, '"version":"99.0"');
    let loads = 0;
    const p = await make({
      extensions: [
        standStub(async () => {
          loads++;
          return standIn(standLog());
        }),
      ],
    });
    const r = await p.commands.run('session.open', { data: text });
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.session.newer' } });
    expect(loads).toBe(0);
  });
});
