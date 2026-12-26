/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { afterEach, describe, expect, it } from 'vitest';
import { createSettings, type SettingsPart } from '../../features/settings/index.js';
import type { StructCommand } from '../../commands/types.js';
import { MemoryStorageArea, memoryStorage, StorageError, type StructStorage } from '../storage.js';
import {
  DefaultPersistConfig,
  type PersistConfig,
  type PersistKeep,
  type StorageIssue,
  StructStores,
} from '../stores.js';

// The stores on memory storage (F-STORE-1…3, 5…7; EC-243, EC-290…EC-295) and the settings commands (F-SET-1…3,
// EC-246). The debounce runs on a timer the test holds; nothing reaches the network.

const ViewerArea = {
  id: 'viewer',
  params: {
    historyLimit: PD.Numeric(10, { min: 0, max: 100 }),
    theme: PD.Select('light', PD.arrayToOptions(['light', 'dark'])),
    canvas: PD.Group({ pixelScale: PD.Numeric(1, { min: 0.1, max: 4 }), fxaa: PD.Boolean(true) }),
  },
};

/** A timer the test holds: `flush` of the stores runs what it scheduled. */
function heldTimer() {
  const due = new Set<() => void>();
  return {
    schedule: (fn: () => void) => {
      due.add(fn);
      return () => due.delete(fn);
    },
    due,
  };
}

const opened: { dispose(): unknown }[] = [];
afterEach(async () => {
  for (const o of opened.splice(0)) await o.dispose();
});

function part(options: Parameters<typeof createSettings>[0] = {}) {
  const issues: StorageIssue[] = [];
  const timer = heldTimer();
  const p = createSettings({
    areas: [ViewerArea],
    report: (i) => issues.push(i as StorageIssue),
    now: () => 1000,
    schedule: timer.schedule,
    ...options,
  });
  opened.push(p);
  return { ...p, issues, timer };
}

const cmd = (p: SettingsPart, id: string) => p.commands.find((c) => c.id === id) as StructCommand<any, any>;
/** `config.persist` with `keep` over the default. */
const keeping = (keep: Partial<PersistKeep>): PersistConfig => ({
  ...DefaultPersistConfig,
  keep: { ...DefaultPersistConfig.keep, ...keep },
});
const signal = new AbortController().signal;
const msg = (c: StructCommand<any, any>, args: object) => {
  const r = c.check?.(args as never, {} as never);
  return typeof r === 'object' && r ? r.message : r;
};
const run = (p: SettingsPart, id: string, args: object = {}) =>
  cmd(p, id).run(args, {} as never, signal, { origin: 'host' });

describe('keys and nothing kept by default', () => {
  it('F-STORE-1: with no storage passed the plugin keeps nothing between visits', async () => {
    const p = part();
    expect(p.stores.keeps).toBe(false);
    // the structured signal Settings' Storage reads (never the message)
    expect(p.settings.keeps).toBe(false);
    expect((await run(p, 'storage.list')).message).toBe('This viewer keeps nothing between visits');
  });

  it('keys are <persistKey>/<store>/v<version>[/<id>]', () => {
    const s = new StructStores({ persistKey: 'struct-viewer' });
    opened.push(s);
    expect(s.key('settings')).toBe('struct-viewer/settings/v1');
    expect(s.key('sessions', 'abc')).toBe('struct-viewer/sessions/v1/abc');
    expect(new StructStores().key('layout')).toBe('layout/v1');
  });

  it('what is not written yet is asked for at once as the page goes (onLeave), until disposal', async () => {
    let leave: (() => void) | undefined;
    const asked: string[] = [];
    // a write is slower than the page takes to go
    const storage: StructStorage = {
      ...memoryStorage(),
      set: async (key) => {
        asked.push(key);
        await new Promise((r) => setTimeout(r, 5));
      },
      onLeave: (fn) => {
        leave = fn;
        return () => (leave = undefined);
      },
    };
    const timer = heldTimer();
    const s = new StructStores({ storage, persistKey: 'leave', schedule: timer.schedule });
    s.claim();
    // two past their debounce, the second behind the first in the queue, and one still waiting
    s.writePreference('layout', { seq: 1 });
    s.writePreference('keymap', { a: 1 });
    for (const f of [...timer.due]) f();
    s.writePreference('settings', { theme: 'dark' });
    await Promise.resolve();
    expect(asked).toEqual(['leave/layout/v1']);
    leave!();
    expect(asked).toEqual(['leave/layout/v1', 'leave/keymap/v1', 'leave/settings/v1']);
    await s.dispose();
    expect(leave).toBeUndefined();
  });

  it('two plugins with one persist key are refused; the key is free again after disposal', async () => {
    const a = new StructStores({ persistKey: 'k-one' });
    a.claim();
    expect(() => new StructStores({ persistKey: 'k-one' }).claim()).toThrow(StorageError);
    await a.dispose();
    const b = new StructStores({ persistKey: 'k-one' });
    b.claim();
    await b.dispose();
  });
});

describe('after dispose', () => {
  it('a preference written after dispose is never kept: no timer, nothing written after the key is free', async () => {
    const storage = memoryStorage();
    const timer = heldTimer();
    const s = new StructStores({ storage, persistKey: 'after-dispose', schedule: timer.schedule });
    s.claim();
    await s.dispose();
    s.writePreference('settings', { viewer: { theme: 'dark' } });
    expect(timer.due.size).toBe(0);
    for (const fn of [...timer.due]) fn();
    await s.flush();
    expect(await storage.keys('after-dispose/')).toEqual([]);
  });
});

describe('each store round-trips', () => {
  it('F-STORE-1: settings and layout are kept, differences from the defaults only, debounced', async () => {
    const area = new MemoryStorageArea();
    const p = part({ storage: memoryStorage({ area }), persistKey: 'rt-1' });
    await run(p, 'settings.set', { area: 'viewer', values: { theme: 'dark', canvas: { pixelScale: 2 } } });
    await run(p, 'settings.set', { area: 'layout', values: { left: { width: 300 } } });
    expect(area.values.size).toBe(0);
    expect(p.timer.due.size).toBe(2);
    await p.stores.flush();
    expect(JSON.parse(area.values.get('rt-1/settings/v1')!)).toEqual({
      version: 1,
      time: 1000,
      value: { viewer: { theme: 'dark', canvas: { pixelScale: 2 } } },
    });
    await p.dispose();

    const q = part({ storage: memoryStorage({ area }), persistKey: 'rt-1' });
    await q.load();
    expect(q.settings.get('viewer')).toEqual({
      historyLimit: 10,
      theme: 'dark',
      canvas: { pixelScale: 2, fxaa: true },
    });
    expect(q.settings.get('layout')).toEqual({ left: { width: 300 } });
  });

  it('F-STORE-5: a session and a preset kept by id, listed with their size and time', async () => {
    const p = part({
      storage: memoryStorage(),
      persistKey: 'rt-2',
      config: keeping({ sessions: true, presets: true }),
    });
    await p.stores.writeItem('sessions', 's1', { tree: [1, 2, 3] });
    await p.stores.writeItem('presets', 'p1', { look: 'mine' });
    expect(await p.stores.readItem('sessions', 's1')).toEqual({ tree: [1, 2, 3] });
    const rows = (await run(p, 'storage.list')).data;
    expect(rows).toEqual([
      { store: 'presets', id: 'p1', bytes: 15, time: 1000 },
      { store: 'sessions', id: 's1', bytes: 16, time: 1000 },
    ]);
  });

  it('F-SESS-9: the light restore is kept and replaced when on', async () => {
    const p = part({
      storage: memoryStorage(),
      config: {
        ...DefaultPersistConfig,
        keep: { ...DefaultPersistConfig.keep, restore: true },
        restore: { maxBytes: 100 },
      },
    });
    expect(await p.stores.writeRestore({ scene: 1 })).toBe(true);
    expect(await p.stores.writeRestore({ scene: 2 })).toBe(true);
    expect(await p.stores.read('restore')).toEqual({ scene: 2 });
  });
});

describe('what is kept (config.persist.keep)', () => {
  const keys = async (storage: StructStorage, p: SettingsPart) => {
    await p.stores.flush();
    return (await storage.keys('')).sort();
  };

  it('by default the settings and the layout only: a saved look is the visit’s, the scene is not written', async () => {
    const storage = memoryStorage();
    const p = part({ storage });
    await run(p, 'settings.set', { area: 'viewer', values: { theme: 'dark' } });
    await run(p, 'settings.set', { area: 'layout', values: { left: 1 } });
    await p.stores.writeItem('presets', 'mine', { look: 1 });
    expect(await p.stores.writeRestore({ scene: 1 })).toBe(false);
    await expect(p.stores.writeItem('sessions', 's', {})).rejects.toMatchObject({
      code: 'struct.storage.unavailable',
    });
    expect(await keys(storage, p)).toEqual(['layout/v1', 'settings/v1']);
    // it works for the visit, and is not listed as kept
    expect(await p.stores.readItem('presets', 'mine')).toEqual({ look: 1 });
    expect(Object.keys(await p.stores.items('presets'))).toEqual(['mine']);
    expect((await p.stores.list()).map((r) => r.store)).toEqual(['settings', 'layout']);
    await p.stores.removeItem('presets', 'mine');
    expect(await p.stores.items('presets')).toEqual({});
  });

  it('an item of the visit and a kept one of its id: removing one leaves the other', async () => {
    const storage = memoryStorage();
    await part({ storage, config: keeping({ presets: true }) }).stores.writeItem('presets', 'mine', { kept: 1 });
    const p = part({ storage });
    await p.stores.writeItem('presets', 'mine', { visit: 1 });
    await p.stores.removeItem('presets', 'mine');
    expect((await p.stores.list()).map((r) => r.id)).toEqual(['mine']);
    await p.stores.writeItem('presets', 'mine', { visit: 1 });
    await run(p, 'storage.forget', { store: 'presets', id: 'mine' });
    expect(await p.stores.list()).toEqual([]);
    expect(await p.stores.readItem('presets', 'mine')).toEqual({ visit: 1 });
  });

  it('nothing: what is set holds for the visit, what was kept before is neither read nor written, and can be forgotten', async () => {
    const storage: StructStorage = { ...memoryStorage(), keepsBetweenVisits: true };
    const before = { version: 1, time: 5, value: { viewer: { historyLimit: 20 } } };
    await storage.set('settings/v1', before);
    const p = part({ storage, config: keeping({ settings: false, layout: false }) });
    await p.load();
    expect(p.settings.get('viewer').historyLimit).toBe(10);
    await run(p, 'settings.set', { area: 'viewer', values: { theme: 'dark' } });
    await run(p, 'settings.set', { area: 'layout', values: { left: 1 } });
    expect(p.settings.get('viewer').theme).toBe('dark');
    expect(await keys(storage, p)).toEqual(['settings/v1']);
    expect(await storage.get('settings/v1')).toEqual(before);
    expect((await p.stores.list()).map((r) => r.store)).toEqual(['settings']);
    expect((await run(p, 'storage.list')).message).toBe('1 kept');
    await run(p, 'storage.forget', { store: 'settings' });
    expect(await keys(storage, p)).toEqual([]);
    // the visit's own stays
    expect(p.settings.get('viewer').theme).toBe('dark');
    expect((await run(p, 'storage.list')).message).toBe('This viewer keeps nothing between visits');
  });

  it('some areas: only theirs is written and read; another tab’s write leaves the others as they are', async () => {
    const area = new MemoryStorageArea();
    const areas = [ViewerArea, { id: 'device', params: { scale: PD.Numeric(1) } }];
    const of = (settings: readonly string[]) =>
      part({ areas, storage: memoryStorage({ area }), config: keeping({ settings }) });
    const a = of(['device']);
    const b = of(['device', 'viewer']);
    await a.load();
    await b.load();
    await run(a, 'settings.set', { area: 'viewer', values: { theme: 'dark' } });
    await run(a, 'settings.set', { area: 'device', values: { scale: 2 } });
    await a.stores.flush();
    expect(await a.stores.read('settings')).toEqual({ device: { scale: 2 } });
    await run(b, 'settings.set', { area: 'viewer', values: { historyLimit: 50 } });
    await run(b, 'settings.set', { area: 'device', values: { scale: 3 } });
    await b.stores.flush();
    await new Promise((r) => setTimeout(r, 0));
    expect(a.settings.get('device').scale).toBe(3);
    expect(a.settings.get('viewer')).toMatchObject({ theme: 'dark', historyLimit: 10 });
    // and what it does not keep stays in the storage as the other tab left it
    await run(a, 'settings.set', { area: 'device', values: { scale: 4 } });
    await a.stores.flush();
    expect(await b.stores.read('settings')).toEqual({ device: { scale: 4 }, viewer: { historyLimit: 50 } });
  });
});

describe('versions', () => {
  it('EC-290: a stored value of a newer version is dropped with one info line; the defaults are used', async () => {
    const storage = memoryStorage();
    await storage.set('v-1/settings/v2', { version: 2, time: 0, value: { viewer: { theme: 'dark' } } });
    const p = part({ storage, persistKey: 'v-1' });
    await p.load();
    expect(p.settings.get('viewer').theme).toBe('light');
    expect(p.issues).toEqual([expect.objectContaining({ code: 'struct.storage.dropped', severity: 'info' })]);
  });

  it('EC-290: a value whose own version is unknown is dropped, never an error', async () => {
    const storage = memoryStorage();
    await storage.set('v-2/settings/v1', { version: 7, time: 0, value: {} });
    await storage.set('v-2/layout/v1', 'not an envelope');
    const p = part({ storage, persistKey: 'v-2' });
    await p.load();
    expect(p.issues.map((i) => i.code)).toEqual(['struct.storage.dropped', 'struct.storage.dropped']);
  });

  it('a known older version migrates', async () => {
    const storage = memoryStorage();
    await storage.set('settings/v1', { version: 1, time: 0, value: { theme: 'dark' } });
    const s = new StructStores({
      storage,
      versions: { settings: 2, keymap: 1, layout: 1, presets: 1, sessions: 1, restore: 1 },
      migrations: { settings: { 1: (v) => ({ viewer: v }) } },
    });
    opened.push(s);
    expect(await s.read('settings')).toEqual({ viewer: { theme: 'dark' } });
  });

  it('items migrate with their index; a newer item is not listed', async () => {
    const storage = memoryStorage();
    await storage.set('presets/v1/old', { version: 1, time: 5, value: { color: 'red' } });
    await storage.set('presets/v1', { version: 1, time: 5, value: { old: { bytes: 15, time: 5 } } });
    await storage.set('presets/v3/future', { version: 3, time: 5, value: {} });
    const s = new StructStores({
      storage,
      versions: { settings: 1, keymap: 1, layout: 1, presets: 2, sessions: 1, restore: 1 },
      config: keeping({ presets: true }),
      migrations: { presets: { 1: (v) => ({ look: v }) } },
    });
    opened.push(s);
    expect(Object.keys(await s.items('presets'))).toEqual(['old']);
    expect(await s.readItem('presets', 'old')).toEqual({ look: { color: 'red' } });
  });

  it('a migration that throws drops that value with one line; the read does not reject', async () => {
    const storage = memoryStorage();
    await storage.set('settings/v1', { version: 1, time: 0, value: { theme: 'dark' } });
    const issues: StorageIssue[] = [];
    const s = new StructStores({
      storage,
      report: (i) => issues.push(i),
      versions: { settings: 2, keymap: 1, layout: 1, presets: 1, sessions: 1, restore: 1 },
      migrations: {
        settings: {
          1: () => {
            throw new Error('bad at https://x.org/?k=SECRET');
          },
        },
      },
    });
    opened.push(s);
    expect(await s.read('settings')).toBeUndefined();
    expect(issues).toEqual([expect.objectContaining({ code: 'struct.storage.dropped', severity: 'info' })]);
    expect(issues[0].message).not.toContain('SECRET');
  });

  it('keeping undefined is keeping nothing', async () => {
    const storage = memoryStorage();
    await storage.set('k', 1);
    await storage.set('k', undefined);
    expect(await storage.keys('')).toEqual([]);
  });

  it('a kept setting that no longer fits the params is dropped with one line', async () => {
    const storage = memoryStorage();
    await storage.set('settings/v1', { version: 1, time: 0, value: { viewer: { historyLimit: 1000 } } });
    const p = part({ storage });
    await p.load();
    expect(p.settings.get('viewer').historyLimit).toBe(10);
    expect(p.issues[0].code).toBe('struct.settings.dropped');
  });
});

describe('failures', () => {
  it('EC-243: a throwing store keeps the visit working: preferences run in memory, said once', async () => {
    const storage = memoryStorage();
    storage.fail.get = new Error('SecurityError: blocked');
    storage.fail.set = new Error('SecurityError: blocked');
    storage.fail.keys = new Error('SecurityError: blocked');
    const p = part({
      storage,
      config: { ...DefaultPersistConfig, keep: { ...DefaultPersistConfig.keep, sessions: true } },
    });
    await p.load();
    const r = await run(p, 'settings.set', { area: 'viewer', values: { theme: 'dark' } });
    expect(r.changed).toBe(true);
    await p.stores.flush();
    expect(p.settings.get('viewer').theme).toBe('dark');
    expect(p.stores.memoryOnly).toBe(true);
    expect(p.issues.filter((i) => i.code === 'struct.storage.unavailable')).toHaveLength(1);
    // only a command whose purpose is to store fails
    await expect(p.stores.writeItem('sessions', 's', {})).rejects.toMatchObject({ code: 'struct.storage.unavailable' });
  });

  it('EC-291: a session past its budget fails full, naming what is taken and the budget, with the hint', async () => {
    const config: PersistConfig = {
      ...DefaultPersistConfig,
      keep: { ...DefaultPersistConfig.keep, sessions: true },
      sessions: { max: 2, maxBytes: 40 },
      presets: { max: 1, maxBytes: 1000 },
    };
    const p = part({ storage: memoryStorage(), config });
    await p.stores.writeItem('sessions', 'a', 'x'.repeat(10));
    const e = await p.stores.writeItem('sessions', 'b', 'x'.repeat(30)).catch((x) => x);
    expect(e).toMatchObject({
      code: 'struct.storage.full',
      detail: 'Download it instead, or forget something in Storage',
    });
    expect(e.message).toBe('Not kept: sessions holds 1 of 2 items, 44 of 40 bytes with this one');
    await p.stores.writeItem('presets', 'p', {});
    await expect(p.stores.writeItem('presets', 'q', {})).rejects.toMatchObject({ code: 'struct.storage.full' });
    // replacing an item is not one more
    await p.stores.writeItem('presets', 'p', { again: true });
  });

  it('EC-291: a storage that is full fails the save full and keeps nothing half-written', async () => {
    const storage = memoryStorage({ quotaBytes: 120 });
    const p = part({
      storage,
      config: { ...DefaultPersistConfig, keep: { ...DefaultPersistConfig.keep, sessions: true } },
    });
    await expect(p.stores.writeItem('sessions', 'big', 'x'.repeat(200))).rejects.toMatchObject({
      code: 'struct.storage.full',
    });
    expect([...storage.area.values.keys()]).toEqual([]);
    expect(p.stores.memoryOnly).toBe(false);
  });

  it('sessions kept in the browser are off unless configured', async () => {
    const p = part({ storage: memoryStorage() });
    await expect(p.stores.writeItem('sessions', 's', {})).rejects.toMatchObject({ code: 'struct.storage.unavailable' });
  });

  it('a preference past its budget is not kept, with one warning; the command still succeeds', async () => {
    const storage = memoryStorage();
    const p = part({ storage, config: { ...DefaultPersistConfig, layout: { maxBytes: 20 } } });
    expect((await run(p, 'settings.set', { area: 'layout', values: { panes: 'x'.repeat(50) } })).changed).toBe(true);
    await p.stores.flush();
    expect(storage.area.values.size).toBe(0);
    expect(p.issues).toEqual([expect.objectContaining({ code: 'struct.storage.full', severity: 'warning' })]);
  });

  it('EC-295: the light restore past its budget is not kept, said once, and the previous one removed', async () => {
    const storage = memoryStorage();
    const p = part({
      storage,
      config: {
        ...DefaultPersistConfig,
        keep: { ...DefaultPersistConfig.keep, restore: true },
        restore: { maxBytes: 20 },
      },
    });
    await p.stores.writeRestore({ a: 1 });
    expect(await p.stores.writeRestore({ a: 'x'.repeat(30) })).toBe(false);
    expect(await p.stores.writeRestore({ a: 'x'.repeat(30) })).toBe(false);
    expect(await p.stores.read('restore')).toBeUndefined();
    expect(p.issues).toHaveLength(1);
  });
});

describe('F-STORE-7: two tabs', () => {
  it('two tabs saving different items at once keep both (the index never orphans one)', async () => {
    const area = new MemoryStorageArea();
    const config = keeping({ presets: true });
    const a = part({ storage: memoryStorage({ area }), config });
    const b = part({ storage: memoryStorage({ area }), config });
    await Promise.all([
      a.stores.writeItem('presets', 'from-a', { a: 1 }),
      b.stores.writeItem('presets', 'from-b', { b: 1 }),
    ]);
    expect(Object.keys(await a.stores.items('presets')).sort()).toEqual(['from-a', 'from-b']);
    expect(Object.keys(await b.stores.items('presets')).sort()).toEqual(['from-a', 'from-b']);
    await a.stores.forget('presets', 'from-b');
    expect(Object.keys(await b.stores.items('presets'))).toEqual(['from-a']);
  });

  it('EC-292: a change in one tab is re-read by the other; last write wins per key', async () => {
    const area = new MemoryStorageArea();
    const a = part({ storage: memoryStorage({ area }) });
    const b = part({ storage: memoryStorage({ area }) });
    await a.load();
    await b.load();
    await run(a, 'settings.set', { area: 'viewer', values: { theme: 'dark' } });
    await a.stores.flush();
    await b.stores.flush();
    // the re-read is asynchronous: wait for the other tab's read to land
    await new Promise((r) => setTimeout(r, 0));
    expect(b.settings.get('viewer').theme).toBe('dark');
    await run(b, 'settings.set', { area: 'viewer', values: { theme: 'light' } });
    await b.stores.flush();
    await new Promise((r) => setTimeout(r, 0));
    expect(a.settings.get('viewer').theme).toBe('light');
  });

  it('crossTab off: each tab keeps its own until it reloads', async () => {
    const area = new MemoryStorageArea();
    const config = { ...DefaultPersistConfig, crossTab: 'off' as const };
    const a = part({ storage: memoryStorage({ area }), config });
    const b = part({ storage: memoryStorage({ area }), config });
    await run(a, 'settings.set', { area: 'viewer', values: { theme: 'dark' } });
    await a.stores.flush();
    await new Promise((r) => setTimeout(r, 0));
    expect(b.settings.get('viewer').theme).toBe('light');
  });
});

describe('privacy: forget and clear', () => {
  it('F-STORE-6: forgetting one item says what went; the rest stays', async () => {
    const p = part({ config: keeping({ presets: true }), storage: memoryStorage() });
    await p.stores.writeItem('presets', 'a', 1);
    await p.stores.writeItem('presets', 'b', 2);
    expect((await run(p, 'storage.forget', { store: 'presets', id: 'a' })).message).toBe('Forgot presets a');
    expect(Object.keys(await p.stores.items('presets'))).toEqual(['b']);
  });

  it('forgetting a preference store by id is refused on the id', () => {
    const forget = cmd(part({ storage: memoryStorage() }), 'storage.forget');
    expect(forget.check?.({ store: 'settings', id: 'x' }, {} as never)).toMatchObject({
      code: 'struct.storage.no-items',
      field: 'id',
    });
    expect(forget.check?.({ store: 'presets', id: 'x' }, {} as never)).toBeUndefined();
    expect(forget.check?.({ store: 'settings' }, {} as never)).toBeUndefined();
  });

  it('F-STORE-3: forgetting settings resets the running values to their defaults', async () => {
    const storage = memoryStorage();
    const p = part({ storage });
    await run(p, 'settings.set', { area: 'viewer', values: { theme: 'dark' } });
    await p.stores.flush();
    await run(p, 'storage.forget', { store: 'settings' });
    expect(p.settings.get('viewer').theme).toBe('light');
    expect(await storage.keys('')).toEqual([]);
  });

  it('F-STORE-6: Forget everything asks first: without confirm its check refuses (invalid) and nothing is forgotten', async () => {
    const storage = memoryStorage();
    const p = part({ storage });
    await p.stores.writeItem('presets', 'a', 1);
    const clear = cmd(p, 'storage.clear');
    expect(clear.check?.({}, {} as never)).toEqual({
      message: 'Forget everything asks first: run it with confirm',
      code: 'struct.storage.confirm-required',
      field: 'confirm',
    });
    await expect(clear.run({}, {} as never, signal, {})).rejects.toThrow('asks first');
    expect(Object.keys(await p.stores.items('presets'))).toEqual(['a']);
  });

  it('an empty id forgets the whole store, as no id does', async () => {
    const p = part({ config: keeping({ presets: true }), storage: memoryStorage() });
    await p.stores.writeItem('presets', 'a', 1);
    expect((await run(p, 'storage.forget', { store: 'presets', id: '' })).message).toBe('Forgot presets');
    expect(await p.stores.items('presets')).toEqual({});
  });

  it('F-STORE-2: the layout is kept and restored; forgetting it (Reset layout) returns the defaults', async () => {
    const area = new MemoryStorageArea();
    const p = part({ storage: memoryStorage({ area }) });
    await run(p, 'settings.set', { area: 'layout', values: { docks: { left: 280 }, pinned: ['scene'] } });
    await p.stores.flush();
    const q = part({ storage: memoryStorage({ area }) });
    await q.load();
    expect(q.settings.get('layout')).toEqual({ docks: { left: 280 }, pinned: ['scene'] });
    await run(q, 'storage.forget', { store: 'layout' });
    expect(q.settings.get('layout')).toEqual({});
  });

  it('EC-293: storage.clear while a save runs: the save completes first, then everything is cleared', async () => {
    const storage = memoryStorage();
    const p = part({ storage, persistKey: 'ec-293' });
    await storage.set('other/settings/v1', { version: 1, time: 0, value: {} });
    const save = p.stores.writeItem('presets', 'a', { big: 'x'.repeat(1000) });
    await run(p, 'settings.set', { area: 'viewer', values: { theme: 'dark' } });
    const clear = run(p, 'storage.clear', { confirm: true });
    await save;
    await clear;
    expect(await storage.keys('ec-293/')).toEqual([]);
    expect(await storage.keys('other/')).toEqual(['other/settings/v1']);
    expect(p.settings.get('viewer').theme).toBe('light');
    await p.stores.flush();
    expect(await storage.keys('ec-293/')).toEqual([]);
  });
});

describe('the settings commands', () => {
  it('F-SET-2, EC-246: unknown names fail with the allowed keys; out of range with the range', () => {
    const p = part();
    const set = cmd(p, 'settings.set');
    expect(set.check?.({ area: 'viewer', values: { colour: 1 } } as never, {} as never)).toMatchObject({
      code: 'struct.settings.invalid',
      data: { field: 'viewer.colour' },
    });
    expect(msg(set, { area: 'viewer', values: { colour: 1 } })).toBe(
      'Unknown argument "viewer.colour". Allowed: historyLimit, theme, canvas.',
    );
    expect(msg(set, { area: 'viewer', values: { canvas: { pixelScale: 9 } } })).toBe(
      '"viewer.canvas.pixelScale" takes a number in 0.1–4.',
    );
    expect(msg(set, { area: 'viewer', values: { theme: 'blue' } })).toContain('Allowed: light, dark');
    expect(msg(set, { area: 'nope', values: {} })).toBe(
      'Unknown settings area "nope". Allowed: viewer, layout, behaviors.',
    );
    expect(msg(set, { area: 'behaviors', values: { 'camera.behavior.frame-on-load': 3 } })).toContain('takes {');
  });

  it("a host's values for the run (config.settings.overrides) win over the kept ones and are never kept", async () => {
    const area = new MemoryStorageArea();
    // a visit before kept pixelScale 2
    const before = part({ storage: memoryStorage({ area }), persistKey: 'hd-1' });
    await before.load();
    await run(before, 'settings.set', { area: 'viewer', values: { canvas: { pixelScale: 2 } } });
    await before.stores.flush();
    await before.dispose();
    // a link's ?pixel-scale=2 (equal to the kept one), then a change of something else: the kept value survives
    const same = part({
      storage: memoryStorage({ area }),
      persistKey: 'hd-1',
      overrides: { viewer: { canvas: { pixelScale: 2 } } },
    });
    await same.load();
    await run(same, 'settings.set', { area: 'viewer', values: { theme: 'dark' } });
    await same.stores.flush();
    expect(JSON.parse(area.values.get('hd-1/settings/v1')!).value).toEqual({
      viewer: { theme: 'dark', canvas: { pixelScale: 2 } },
    });
    await same.dispose();
    // a link's ?pixel-scale=1.5: shown for the visit over the kept 2, never kept; what the person sets wins over it
    const link = part({
      storage: memoryStorage({ area }),
      persistKey: 'hd-1',
      overrides: { viewer: { canvas: { pixelScale: 1.5 } } },
    });
    await link.load();
    expect(link.settings.get('viewer')).toMatchObject({ theme: 'dark', canvas: { pixelScale: 1.5 } });
    await run(link, 'settings.set', { area: 'viewer', values: { historyLimit: 20 } });
    await link.stores.flush();
    expect(JSON.parse(area.values.get('hd-1/settings/v1')!).value).toEqual({
      viewer: { historyLimit: 20, theme: 'dark', canvas: { pixelScale: 2 } },
    });
    await run(link, 'settings.set', { area: 'viewer', values: { canvas: { pixelScale: 3 } } });
    expect(link.settings.get('viewer')).toMatchObject({ canvas: { pixelScale: 3 } });
    // forgotten: the defaults with the host's over them
    await run(link, 'storage.forget', { store: 'settings' });
    expect(link.settings.get('viewer')).toMatchObject({ theme: 'light', canvas: { pixelScale: 1.5 } });
    expect(() => part({ overrides: { viewer: { theme: 'blue' } } })).toThrow(/theme/);
  });

  it('F-SET-2: "already so" changes nothing and keeps nothing', async () => {
    const p = part({ storage: memoryStorage() });
    const r = await run(p, 'settings.set', { area: 'viewer', values: { theme: 'light' } });
    expect(r).toMatchObject({ changed: false, message: 'Already so' });
    expect(p.timer.due.size).toBe(0);
  });

  it('F-SET-1: a preference is never an undo step and never runs from a link', () => {
    const p = part();
    for (const c of p.commands) {
      expect(c.effect).not.toBe('commit');
      expect(c.safe).toBeFalsy();
    }
  });

  it('F-SET-3: settings.get returns one area or all of them', async () => {
    const p = part();
    expect((await run(p, 'settings.get', { area: 'viewer' })).data).toMatchObject({ theme: 'light' });
    expect(Object.keys((await run(p, 'settings.get')).data)).toEqual(['viewer', 'layout', 'behaviors']);
    expect(p.settings.device.value).toEqual({});
  });
});
