/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import type { StructBehavior } from '../../behaviors/types.js';
import { Keys } from '../../features/keys/index.js';
import { personKeys, remapUpdate } from '../../features/keys/remap.js';
import { keyInputOf } from '../../features/keys/key-event.js';
import { buildKeymap, candidates, keyId } from '../../features/keys/keymap.js';
import { MemoryStorageArea, memoryStorage } from '../../persistence/storage.js';
import type { StructPluginInternals } from '../../plugin.js';
import type { StructFeature } from '../../spec.js';
import { type TestStructPluginOptions, testStructPlugin } from '../../testing.js';
import type { StructCommand } from '../types.js';

// The keys (plugin › Keys): `core.behavior.keys` over the commands' own keys and the defaults; scopes, nearest first;
// the table's layers; EC-390 for keys; the keymap model and its conflicts. One plugin for the file, its table reset
// before each test.

const ran: string[] = [];
const command = (id: string, extra: Partial<StructCommand> = {}): StructCommand => ({
  id,
  title: id,
  category: 'Test',
  effect: 'view',
  run: async () => {
    ran.push(id);
    return { changed: false };
  },
  ...extra,
});

let made = false;
let generated: { stale(): void } | undefined;
const KeysTest: StructFeature = {
  id: 'keys-test',
  title: 'Keys test',
  commands: () => [
    command('keys-test.global', { shortcut: { key: 'g' } }),
    command('keys-test.canvas', { shortcut: { key: 'g' }, scope: 'canvas' }),
    command('keys-test.refused', { shortcut: { key: 'h' }, scope: 'canvas', when: () => 'Not now' }),
    command('keys-test.h', { shortcut: { key: 'h' } }),
    command('keys-test.mod-refused', { shortcut: { key: 'j', mod: true }, when: () => 'Not now' }),
    command('keys-test.plain-refused', { shortcut: { key: 'u' }, when: () => 'Not now' }),
    command('keys-test.other', { shortcut: { key: 'q' } }),
    command('keys-test.same', { shortcut: { key: 'q' } }),
  ],
  generated: [{ prefix: 'keys-test.gen' }],
  init(ctx) {
    const lazy = ctx.generated.register({
      make: () => (made ? [command('keys-test.gen.one')] : []),
    });
    // the file's plugin's (made first): another plugin of a test never takes it
    generated ??= lazy;
    return () => {
      lazy.dispose();
      if (generated === lazy) generated = undefined;
    };
  },
};

const None = { shift: false, alt: false, control: false, meta: false };
const options = (more: TestStructPluginOptions = {}): TestStructPluginOptions => ({
  features: [Keys, KeysTest],
  ...more,
});

let plugin: StructPluginInternals;
const press = async (key: string, scope = 'global') => {
  const command = plugin.input.keyInput(key, None, scope);
  await plugin.settle({ frames: false });
  return command;
};
const issues = (code: string) => plugin.issues.value.filter((i) => i.code === code);

beforeAll(async () => {
  plugin = (await testStructPlugin(options())) as StructPluginInternals;
});
afterAll(() => plugin.dispose());
// Each test starts from the commands' own keys: the person's layer forgotten, the host's entries a test made cleared (an
// entry merged as `undefined` stands for none).
const TableIds = ['keys-test.global', 'keys-test.h', 'keys-test.same', 'keys-test.gen.one', 'host.absent'];
beforeEach(async () => {
  ran.length = 0;
  made = false;
  generated?.stale();
  await plugin.behaviors.reset('core.behavior.keys');
  const cleared = Object.fromEntries(TableIds.map((id) => [id, undefined]));
  await plugin.behaviors.update('core.behavior.keys', { table: cleared as never });
});

describe('keys', () => {
  it('chords are read once, written with `mod`: modifiers and names in one order, a symbol’s Shift its own', () => {
    expect(keyId('shift+mod+P')).toBe('mod+shift+p');
    expect(keyId('ctrl+z')).toBe('mod+z');
    expect(keyId('alt+←')).toBe('alt+arrowleft');
    expect(keyId('shift+?')).toBe('?');
    expect(keyId('mod++')).toBe('mod++');
    expect(keyId('hyper+x')).toBeUndefined();
    expect(keyId('')).toBeUndefined();
  });

  it('F-CMD-12: a command’s own key runs it; the history’s are mod+z and shift+mod+z', async () => {
    expect(await press('g')).toBe('keys-test.global');
    expect(ran).toEqual(['keys-test.global']);
    const keymap = plugin.models.keys.keymap.value;
    expect(keymap.bindings.find((b) => b.command === 'history.undo')).toMatchObject({
      keys: ['mod+z'],
      layer: 'command',
    });
    expect(keymap.bindings.find((b) => b.command === 'history.redo')?.keys).toEqual(['mod+shift+z']);
  });

  it('the nearest scope wins: in the canvas its own command, elsewhere the global one', async () => {
    expect(await press('g', 'canvas')).toBe('keys-test.canvas');
    expect(await press('g', 'panel:scene')).toBe('keys-test.global');
    expect(ran).toEqual(['keys-test.canvas', 'keys-test.global']);
  });

  it('EC-20: a scoped command that cannot run never swallows the global one', async () => {
    expect(await press('h', 'canvas')).toBe('keys-test.h');
    expect(ran).toEqual(['keys-test.h']);
  });

  it('a refused command takes a key that never types (refused with its reason), never a plain one', async () => {
    expect(await press('mod+j')).toBe('keys-test.mod-refused');
    expect(info()?.last).toMatchObject({ command: 'keys-test.mod-refused', outcome: { ok: false, code: 'blocked' } });
    expect(await press('u')).toBeUndefined();
    expect(ran).toEqual([]);
  });

  it('a key nobody takes goes on as a `key` event', async () => {
    const heard: string[] = [];
    const off = plugin.on('key', (e) => heard.push(e.key));
    expect(await press('x')).toBeUndefined();
    off();
    expect(heard).toEqual(['x']);
  });

  it('F-CMD-13: a host’s table replaces a command’s keys by entry; `null` takes them away', async () => {
    await plugin.behaviors.update('core.behavior.keys', { table: { 'keys-test.global': ['shift+g', 'mod+g'] } });
    expect(await press('g', 'panel:scene')).toBeUndefined();
    expect(await press('shift+g')).toBe('keys-test.global');
    expect(await press('mod+g')).toBe('keys-test.global');
    await plugin.behaviors.update('core.behavior.keys', { table: { 'keys-test.h': null } });
    expect(await press('h')).toBeUndefined();
    // merged by entry: the first entry stays
    expect(await press('shift+g')).toBe('keys-test.global');
  });

  it('a conflict names the command that runs: the table’s over a command’s own, then the order', async () => {
    expect(plugin.models.keys.keymap.value.conflicts).toContainEqual({
      key: 'q',
      scope: 'global',
      runs: 'keys-test.other',
      shadowed: ['keys-test.same'],
    });
    await plugin.behaviors.update('core.behavior.keys', { table: { 'keys-test.same': 'q' } });
    expect(plugin.models.keys.keymap.value.conflicts).toContainEqual({
      key: 'q',
      scope: 'global',
      runs: 'keys-test.same',
      shadowed: ['keys-test.other'],
    });
    expect(await press('q')).toBe('keys-test.same');
  });

  it('EC-390: a default key to a missing command is skipped silently; a host’s is said once', async () => {
    // the minimal composition has no `selection.all`, `help.show`: their default keys say nothing
    expect(issues('struct.keys.missing-command')).toEqual([]);
    expect(await press('mod+a', 'canvas')).toBeUndefined();
    await plugin.behaviors.update('core.behavior.keys', { table: { 'host.absent': 'mod+k' } });
    await plugin.behaviors.update('core.behavior.keys', { table: { 'keys-test.h': 'k' } });
    const said = issues('struct.keys.missing-command');
    expect(said).toHaveLength(1);
    expect(said[0]).toMatchObject({ code: 'struct.keys.missing-command', severity: 'info' });
    expect(said[0].message).toContain('mod+k → host.absent');
    expect(await press('mod+k')).toBeUndefined();
  });

  it('a key that reads as no key is said, and skipped', async () => {
    await plugin.behaviors.update('core.behavior.keys', { table: { 'keys-test.h': ['hyper+h', 'k'] } });
    expect(issues('struct.keys.invalid')[0]).toMatchObject({ code: 'struct.keys.invalid', severity: 'warning' });
    expect(issues('struct.keys.invalid')[0]?.message).toContain('keys-test.h → hyper+h');
    expect(await press('k')).toBe('keys-test.h');
  });

  it('EC-10: a key naming a generated command is accepted before it is made, and runs it once made', async () => {
    const before = issues('struct.keys.missing-command').length;
    await plugin.behaviors.update('core.behavior.keys', { table: { 'keys-test.gen.one': 'y' } });
    expect(issues('struct.keys.missing-command')).toHaveLength(before);
    expect(plugin.models.keys.keymap.value.bindings.find((b) => b.command === 'keys-test.gen.one')).toMatchObject({
      keys: ['y'],
      layer: 'table',
    });
    // not made yet: nothing runs, the key goes on
    expect(await press('y')).toBeUndefined();
    made = true;
    generated?.stale();
    expect(await press('y')).toBe('keys-test.gen.one');
    expect(ran).toEqual(['keys-test.gen.one']);
  });

  it('B-5: a host’s key behavior in the nearest scope takes the key first; the keys’ shadowed one is said', async () => {
    const mine: StructBehavior = {
      id: 'host.behavior.canvas-g',
      label: 'G on the canvas',
      params: {},
      triggers: [{ key: 'canvas' }],
      register(ctx) {
        ctx.key('canvas', (k) => (k.key === 'g' ? 'host.thing' : undefined));
        return { update: () => {}, unregister: () => {} };
      },
    };
    await plugin.behaviors.register(mine);
    try {
      expect(await press('g', 'canvas')).toBe('host.thing');
      expect(ran).toEqual([]);
      expect(plugin.issues.value.map((i) => i.code)).toContain('struct.behavior.shadowed');
    } finally {
      await plugin.behaviors.unregister('host.behavior.canvas-g' as never);
    }
  });
});

describe('one keymap', () => {
  const shortcut = (id: string) => plugin.commands.shortcut(plugin.commands.get(id)!);

  it('ui’s keymap shows the plugin’s: a command’s own key, a default, a remap, a key taken away', async () => {
    expect(shortcut('history.undo')).toEqual({ key: 'z', mod: true });
    expect(shortcut('camera.reset')).toEqual({ key: 'r' });
    await plugin.behaviors.update('core.behavior.keys', { table: { 'history.undo': 'mod+u' } });
    expect(shortcut('history.undo')).toEqual({ key: 'u', mod: true });
    await plugin.behaviors.update('core.behavior.keys', { table: { 'history.undo': null } });
    expect(shortcut('history.undo')).toBeUndefined();
    await plugin.behaviors.update('core.behavior.keys', { table: { 'history.undo': undefined as never } });
    expect(shortcut('history.undo')).toEqual({ key: 'z', mod: true });
  });

  it('`handleKey` is the plugin’s key input: a key runs once, in the scope around its target; a text field keeps it', () => {
    const canvas = { getAttribute: (n: string) => (n === 'data-msui-scope' ? 'canvas' : null) };
    expect(plugin.commands.handleKey({ key: 'g', target: { parentNode: canvas } }, false)).toBe(true);
    expect(plugin.commands.handleKey({ key: 'g' }, false)).toBe(true);
    const field = { tagName: 'INPUT', type: 'text', getAttribute: () => null };
    expect(plugin.commands.handleKey({ key: 'g', target: field }, false)).toBe(false);
    expect(plugin.commands.handleKey({ key: 'g', repeat: true }, false)).toBe(false);
    expect(ran).toEqual(['keys-test.canvas', 'keys-test.global']);
  });
});

describe('the keys’ layers', () => {
  it('the minimal spec has no keys feature: the commands’ own keys run through ui’s `handleKey`', async () => {
    const p = (await testStructPlugin({ features: [KeysTest] })) as StructPluginInternals;
    try {
      expect(p.models.keys).toBeUndefined();
      expect(p.input.keyInput('g', None, 'global')).toBeUndefined();
      expect(p.commands.handleKey({ key: 'g' }, false)).toBe(true);
      expect(p.commands.shortcut(p.commands.get('history.undo')!)).toEqual({ key: 'z', mod: true });
    } finally {
      await p.dispose();
    }
  });

  it('a table entry of another shape is refused in every layer, never a broken keymap', async () => {
    const bad = { table: { 'camera.frame': 5 } } as never;
    // the composition's: creation fails
    await expect(
      testStructPlugin(options({ overrides: { 'core.behavior.keys': { params: bad } } })),
    ).rejects.toMatchObject({ code: 'struct.compose.invalid-options' });
    // a host's: refused, nothing changed
    const r = await plugin.behaviors.update('core.behavior.keys', bad);
    expect(r).toMatchObject({ ok: false, code: 'invalid', detail: { code: 'struct.behavior.invalid' } });
    expect(r.ok || r.field).toBe('params.table.camera.frame');
    expect(plugin.models.keys.keymap.value.bindings.length).toBeGreaterThan(0);
    // a person's kept one (another tab's write, or an older version's): dropped when read, the defaults used
    const area = new MemoryStorageArea();
    const a = (await testStructPlugin(options({ storage: memoryStorage({ area }) }))) as StructPluginInternals;
    a.models.settings.set('behaviors', { 'core.behavior.keys': { params: { table: { 'camera.frame': 5 } } } });
    expect(a.issues.value.find((i) => i.message.includes('core.behavior.keys'))).toMatchObject({
      code: 'struct.settings.dropped',
    });
    expect(a.input.keyInput('g', None, 'global')).toBe('keys-test.global');
    await a.dispose();
    const b = (await testStructPlugin(options({ storage: memoryStorage({ area }) }))) as StructPluginInternals;
    try {
      expect(b.input.keyInput('g', None, 'global')).toBe('keys-test.global');
    } finally {
      await b.dispose();
    }
  });

  it('`+` alone is the plus key', () => {
    expect(keyId('+')).toBe('+');
  });

  it('F-CMD-13: a person’s remap is kept in `settings` and read at the next start; reset forgets it', async () => {
    const area = new MemoryStorageArea();
    const a = (await testStructPlugin(options({ storage: memoryStorage({ area }) }))) as StructPluginInternals;
    await a.commands.run('behavior.update', { id: 'core.behavior.keys', params: { table: { 'keys-test.h': 'n' } } });
    expect(a.models.settings.get('behaviors')).toEqual({
      'core.behavior.keys': { params: { table: { 'keys-test.h': 'n' } } },
    });
    await a.dispose();
    const b = (await testStructPlugin(options({ storage: memoryStorage({ area }) }))) as StructPluginInternals;
    try {
      expect(b.input.keyInput('n', None, 'global')).toBe('keys-test.h');
      await b.behaviors.reset('core.behavior.keys');
      expect(b.input.keyInput('n', None, 'global')).toBeUndefined();
    } finally {
      await b.dispose();
    }
  });

  it('Help’s remap is one `update` of origin person: kept, listed as the person’s, several keys; Reset brings the host’s back', async () => {
    const area = new MemoryStorageArea();
    const a = (await testStructPlugin(options({ storage: memoryStorage({ area }) }))) as StructPluginInternals;
    try {
      const shortcuts = (id: string) => a.commands.shortcuts(a.commands.get(id)!).map((c) => c.key);
      // the host gives H a key; the person changes it to two (one step), which is what is kept and listed as theirs
      await a.behaviors.update('core.behavior.keys', { table: { 'keys-test.h': 'k' } });
      const r = await a.commands.run('behavior.update', remapUpdate({ 'keys-test.h': ['n', 'mod+n'] }));
      expect(r.ok).toBe(true);
      expect(personKeys(a.models.settings).value).toEqual({ 'keys-test.h': ['n', 'mod+n'] });
      expect(a.models.settings.get('behaviors')).toEqual({
        'core.behavior.keys': { params: { table: { 'keys-test.h': ['n', 'mod+n'] } } },
      });
      expect(shortcuts('keys-test.h')).toEqual(['n', 'n']);
      expect(a.input.keyInput('n', None, 'global')).toBe('keys-test.h');
      // the person's conflict names the one that runs: the table's over a command's own
      await a.commands.run('behavior.update', remapUpdate({ 'keys-test.other': ['g'] }));
      expect(a.models.keys.keymap.value.conflicts).toContainEqual({
        key: 'g',
        scope: 'global',
        runs: 'keys-test.other',
        shadowed: ['keys-test.global'],
      });
      // Reset is the person's entry gone: the host's key shows again, nothing of H kept
      await a.commands.run('behavior.update', remapUpdate({ 'keys-test.h': undefined }));
      expect(personKeys(a.models.settings).value).toEqual({ 'keys-test.other': 'g' });
      expect(shortcuts('keys-test.h')).toEqual(['k']);
      // Clear is `null`, kept as none
      await a.commands.run('behavior.update', remapUpdate({ 'keys-test.h': null }));
      expect(shortcuts('keys-test.h')).toEqual([]);
      expect(personKeys(a.models.settings).value['keys-test.h']).toBeNull();
    } finally {
      await a.dispose();
    }
  });

  it('several keys per command reach ui’s keymap: a default’s list, each key shown', () => {
    const back = plugin.commands.get('camera.back')!;
    expect(plugin.commands.shortcuts(back)).toEqual([{ key: 'b' }, { key: 'arrowleft', alt: true }]);
  });

  it('a scoped key over a global one is no conflict but a shadow: inside its scope it runs first', () => {
    const k = buildKeymap(
      [
        { id: 'a', shortcut: { key: 'x' } },
        { id: 'b', shortcut: { key: 'x' }, scope: 'canvas' },
        { id: 'c', shortcut: { key: 'y' } },
      ],
      {},
    );
    expect(k.conflicts).toEqual([]);
    expect(k.shadows).toEqual([{ key: 'x', scope: 'canvas', runs: 'b', shadowed: ['a'] }]);
  });

  it('the keymap alone: candidates nearest first, a table entry for an id not registered binds only when accepted', () => {
    const commands = [
      { id: 'a', shortcut: { key: 'x' } },
      { id: 'b', shortcut: { key: 'x' }, scope: 'canvas' },
    ];
    const keymap = buildKeymap(commands, { 'gen.one': 'z', 'other.one': 'w' }, (id) => id.startsWith('gen.'));
    expect(candidates(keymap, 'x', 'canvas')).toEqual(['b', 'a']);
    expect(candidates(keymap, 'x', 'global')).toEqual(['a']);
    expect(candidates(keymap, 'z', 'global')).toEqual(['gen.one']);
    expect(candidates(keymap, 'w', 'global')).toEqual([]);
  });
});

function info() {
  return plugin.behaviors.list().find((b) => b.id === 'core.behavior.keys');
}

describe('a keydown as the key input', () => {
  // a fake event in a canvas scope: the target's own attributes, its parent the scope
  const scope = { getAttribute: (n: string) => (n === 'data-msui-scope' ? 'canvas' : null) };
  const node = (tagName: string, attrs: Record<string, string> = {}, type?: string) => ({
    tagName,
    ...(type ? { type } : {}),
    parentNode: scope,
    getAttribute: (n: string) => attrs[n] ?? null,
  });
  const down = (key: string, target: object) =>
    keyInputOf({ key, target, composedPath: () => [target, scope] } as never, false);

  it('a plain key refused is said by `handleKey` when asked to (`tell`), never taken', async () => {
    const said: string[] = [];
    const sub = plugin.commands.outcomes.subscribe((o) => void (o.kind === 'blocked' && said.push(o.command.id)));
    const press = (e: object, how?: object) => plugin.commands.handleKey({ key: 'u', ...e } as never, false, how);
    expect(press({})).toBe(false);
    expect(said).toEqual([]);
    expect(press({}, { tell: true })).toBe(false);
    expect(press({ repeat: true }, { tell: true })).toBe(false);
    expect(said).toEqual(['keys-test.plain-refused']);
    sub.unsubscribe();
  });

  it('a focused part keeps the plain keys it uses alone: letters go on, but in an open menu', () => {
    const node = (role: string) => ({ tagName: 'DIV', getAttribute: (n: string) => (n === 'role' ? role : null) });
    const read = (key: string, ...path: object[]) =>
      keyInputOf({ key, target: path[0], composedPath: () => path } as never, false)?.key;
    for (const role of ['treeitem', 'tab', 'option', 'menuitem', 'slider', 'radio']) {
      expect(read('m', node(role)), role).toBe('m');
      for (const key of ['ArrowDown', 'End', 'PageDown', ' ', 'Enter'])
        expect(read(key, node(role)), role + key).toBeUndefined();
    }
    expect(read('m', node('menuitem'), node('menu'))).toBeUndefined();
  });

  it('Space and Enter on a control they press (a button, a link, a check) are its own, never a command; elsewhere a key', () => {
    for (const t of [
      node('BUTTON'),
      node('A', { href: '#x' }),
      node('INPUT', {}, 'checkbox'),
      node('DIV', { role: 'button' }),
      node('SUMMARY'),
    ]) {
      expect(down(' ', t)).toBeUndefined();
      expect(down('Enter', t)).toBeUndefined();
    }
    expect(down(' ', node('DIV'))).toMatchObject({ key: ' ', scope: 'canvas' });
    expect(down(',', node('BUTTON'))).toMatchObject({ key: ',', scope: 'canvas' });
  });
});
