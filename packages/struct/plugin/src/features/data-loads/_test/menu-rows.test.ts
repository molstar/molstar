/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { until } from '@molstar/test-harness/wait';
import { afterEach, describe, expect, it } from 'vitest';
import { createStructMenu } from '../../../commands/menu.js';
import type { StructPluginConfigPatch } from '../../../config.js';
import type { StructPlugin } from '../../../plugin.js';
import { DefaultStructPluginSpec } from '../../../default.js';
import type { StructFeature } from '../../../extension.js';
import { MinimalStructPluginSpec } from '../../../spec-minimal.js';
import { testSecurityDefaults } from '../../../security/policy.js';
import { recordingAssets, testStructPlugin } from '../../../testing.js';

// The command menu's rows from plain text (plugin › Loading › From the command menu): an entry's id, a file's address.

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

/** Every address answered by nothing: what is asked is told, no load succeeds. */
async function setup(config: StructPluginConfigPatch = {}, spec?: { features: StructFeature[] }) {
  const assets = recordingAssets(() => undefined);
  plugin = await testStructPlugin({
    ...(spec && { ...spec, replace: true }),
    assets,
    // hosts it may read: what is not asked is the menu's doing, not the policy's
    config: { ...config, security: { test: testSecurityDefaults({ hosts: ['www.ebi.ac.uk', 'files.test'] }) } },
  });
  const p = plugin;
  const menu = createStructMenu(p);
  return { p, menu, assets, labels: (text: string) => menu.rowsOf(text).map((i) => i.label) };
}

describe("the command menu's rows from plain text", () => {
  it("an entry's id, by the source that says the text is one of its own", async () => {
    const { labels, assets } = await setup();
    expect(labels('1jj2')).toEqual(['Load 1JJ2 from PDB']);
    expect(labels(' 1JJ2 ')).toEqual(['Load 1JJ2 from PDB']);
    expect(labels('pdb_00001jj2')).toEqual(['Load 1JJ2 from PDB']);
    expect(labels('pdb_1000axyz')).toEqual(['Load PDB_1000AXYZ from PDB']);
    expect(labels('PDBDEV_00000012')).toEqual(['Load PDBDEV_00000012 from PDB-IHM']);
    expect(labels('AF-P69905-F1')).toEqual(['Load AF-P69905-F1 from AlphaFold DB']);
    expect(labels('p69905')).toEqual(['Load P69905 from AlphaFold DB']);
    expect(labels('Q14676-2')).toEqual(['Load Q14676-2 from AlphaFold DB']);
    for (const text of ['move', '1jj', '1jj22', 'P6990', 'load 1jj2', 'emd-8004', '']) expect(labels(text)).toEqual([]);
    expect(assets.reads).toEqual([]);
  });

  it("a file's web address: its name and its host, never what it carries", async () => {
    const { labels, assets } = await setup();
    expect(labels('https://files.test/a/model.pdb')).toEqual(['Load model.pdb from files.test']);
    expect(labels('https://me:secret@files.test/model.cif.gz?key=secret#x')).toEqual([
      'Load model.cif.gz from files.test',
    ]);
    // no file by its name, no format this app reads, no web address
    for (const text of [
      'https://files.test/',
      'https://files.test/page.html',
      'https://',
      'https://files.test/a b.pdb',
      'ftp://files.test/model.pdb',
      'file:///model.pdb',
      'model.pdb',
    ])
      expect(labels(text)).toEqual([]);
    expect(assets.reads).toEqual([]);
  });

  it('a session and a MolViewSpec say that they replace what is shown, while something is', async () => {
    const { p, menu, labels } = await setup({}, DefaultStructPluginSpec());
    const [session, story] = ['https://files.test/y.molsx', 'https://files.test/x.mvsj'];
    expect(labels(session)).toEqual(['Open session y.molsx from files.test']);
    Object.defineProperty(p.models.scene.roots, 'value', { get: () => [{}] });
    expect(labels(session)).toEqual(['Open session y.molsx from files.test (replaces the scene)']);
    expect(labels(story)).toEqual(['Open MolViewSpec x.mvsj from files.test (replaces the scene)']);
    expect(menu.rowsOf('https://files.test/model.pdb')[0].label).toBe('Load model.pdb from files.test');
  });

  it('digits alone are a guess; an id with a letter is none', async () => {
    const { menu } = await setup();
    expect(menu.rowsOf('1000').map((r) => [r.label, r.isGuess])).toEqual([['Load 1000 from PDB', true]]);
    expect(menu.rowsOf('1jj2')[0].isGuess).toBeUndefined();
  });

  it('an address the app may not read says why, and cannot be picked', async () => {
    const { menu, p } = await setup();
    const reason = (url: string) => (menu.rowsOf(url)[0] as { reason?: string }).reason;
    expect(reason('https://files.test/model.pdb')).toBeUndefined();
    expect(reason('http://files.test/model.pdb')).toContain('http:');
    expect(reason('https://me:secret@files.test/model.pdb')).toContain('credentials');
    expect(reason('https://me:secret@files.test/model.pdb')).not.toContain('secret');
    expect(reason('https://other.test/model.pdb')).toContain('other.test is not allowed');
    expect(p.issues.value).toEqual([]);
  });

  it('a long name is cut in its middle, a long host at its start: the host is always there', async () => {
    const { labels } = await setup();
    const name = `${'n'.repeat(100)}-final.pdb`;
    expect(labels(`https://files.test/${name}`)).toEqual([`Load ${'n'.repeat(12)}…n-final.pdb from files.test`]);
    const [label] = labels(`https://${'a.'.repeat(60)}files.test/x.pdb`);
    expect(label).toMatch(/^Load x\.pdb from …[a.]+files\.test$/);
    expect(label.length).toBeLessThan(70);
  });

  it('a source whose `reads` throws, or answers with no id, loses its own row; it is said once', async () => {
    const own = { label: 'Lab', url: 'https://lab.test/{id}.cif', format: 'mmcif', binary: false };
    const { p, labels } = await setup({
      data: {
        entries: {
          broken: {
            ...own,
            reads: () => {
              throw new Error('no reader');
            },
          },
          wrong: { ...own, reads: () => true },
          late: { ...own, reads: async () => '1jj2' },
        },
      },
    } as never);
    expect(labels('1jj2')).toEqual(['Load 1JJ2 from PDB']);
    labels('1jj2');
    const said = p.issues.value.filter((i) => i.code === 'struct.menu.rows-failed');
    expect(said.map((i) => i.message)).toEqual([expect.stringContaining('no reader')]);
  });

  it("a pick is the person's load, with the menu's text and nothing else", async () => {
    const { p, menu, assets } = await setup();
    const ended: string[] = [];
    p.commands.outcomes.subscribe((o) => void ended.push(o.command.id));
    const run = () => ({ id: p.commands.runs.value[0]?.command.id, args: p.commands.runs.value[0]?.args });
    expect(menu.rowsOf('pdb_00001jj2')[0].run()).toBeUndefined();
    expect(run()).toEqual({ id: 'data.load-entry', args: { source: 'pdb', ids: '1jj2' } });
    await until(() => p.models.tasks.list.value.length > 0);
    expect(p.models.tasks.list.value.map((t) => t.origin)).toEqual(['person']);
    await until(() => ended.length === 1);
    menu.rowsOf('https://files.test/model.pdb')[0].run();
    expect(run()).toEqual({ id: 'data.load-url', args: { url: 'https://files.test/model.pdb' } });
    await until(() => ended.length === 2);
    expect(assets.reads).toEqual([
      'https://www.ebi.ac.uk/pdbe/entry-files/download/1jj2.bcif',
      'https://files.test/model.pdb',
    ]);
  });

  it("a host's own source says its ids; one that says none has no row", async () => {
    const own = { label: 'Our lab', url: 'https://lab.test/{id}.cif', format: 'mmcif', binary: false };
    const { labels } = await setup({
      data: {
        entries: {
          lab: { ...own, reads: (text: string) => /^LAB-\d+$/.exec(text)?.[0] },
          quiet: own,
        },
      },
    } as never);
    expect(labels('LAB-12')).toEqual(['Load LAB-12 from Our lab']);
    expect(labels('quiet')).toEqual([]);
  });

  it('an app composed without the loads has no such row', async () => {
    const features = MinimalStructPluginSpec().features.filter((f) => f.id !== 'data-loads');
    plugin = await testStructPlugin({ replace: true, features });
    const menu = createStructMenu(plugin);
    expect(menu.rowsOf('1jj2')).toEqual([]);
    expect(menu.rowsOf('https://files.test/model.pdb')).toEqual([]);
  });
});
