/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { recordingAssets, testStructPlugin } from '@molstar/struct-plugin/testing';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { loadArgs, TunnelSourceParams } from '../struct/section.js';
import { ChannelsDbUrl, SbNcbr } from '../struct-plugin.js';
import { channelsDbAnswer, chargesCif, noTunnels } from './struct-fixtures.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';

// SB NCBR's tunnels (the package's `_spec`, Plugin part, Tunnels): ChannelsDB a recording port answering in the
// service's shape (never the network), the app's read policy judging each read.

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

const Pdb = (id: string) => `${ChannelsDbUrl}/channels/pdb/${id}`;

async function setup(serve: Record<string, string>, assets = recordingAssets((url) => serve[url])) {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [SbNcbr],
    assets,
    config: { security: { host: 'app' } },
  });
  return { p: plugin, assets };
}

const run = (p: StructPlugin, id: string, args: object) =>
  p.commands.run(id as never, args as never, { origin: 'person' } as never) as Promise<{
    ok: boolean;
    message?: string;
    value?: unknown;
    detail?: { code?: string };
  }>;
const shapes = (p: StructPlugin) => p.models.scene.roots.value.filter((n) => n.kind === 'shape');
const steps = (p: StructPlugin) => p.models.history.steps.value.length;

describe('SB NCBR tunnels (Struct*)', () => {
  it("loads a PDB entry's tunnels from ChannelsDB, each a shape, in one step; undone whole", async () => {
    const { p, assets } = await setup({ [Pdb('1tqn')]: channelsDbAnswer() });
    const before = steps(p);
    const r = await run(p, 'sb-ncbr.load-tunnels', { source: 'pdb', id: '1tqn' });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    expect(assets.reads).toEqual([Pdb('1tqn')]);
    expect(r.message).toBe('Loaded 3 tunnels of 1tqn');
    // each a root shape named by its tunnel (the engine's shape is "Surface" for every one)
    expect(shapes(p).map((n) => n.label)).toEqual(['Tunnel 1', 'Tunnel 2', 'Tunnel 3']);
    expect(steps(p)).toBe(before + 1);
    expect((await p.commands.run('history.undo', {})).ok).toBe(true);
    await p.settle();
    expect(shapes(p)).toHaveLength(0);
  });

  it('ChannelsDB is asked before the lane: another edit runs meanwhile; asked once, a failure too', async () => {
    let answer!: () => void;
    const answered = new Promise<void>((r) => (answer = r));
    const assets = recordingAssets(
      (url) => (url === Pdb('1tqn') ? channelsDbAnswer() : undefined),
      () => answered,
    );
    const { p } = await setup({}, assets);
    const r = run(p, 'sb-ncbr.load-tunnels', { id: '1tqn' });
    await vi.waitUntil(() => assets.reads.length === 1);
    expect(p.commands.running.value).toBeUndefined();
    expect((await p.commands.group('Edit', async () => {})).ok).toBe(true);
    answer();
    expect(await r).toMatchObject({ ok: true });
    expect((await run(p, 'sb-ncbr.load-tunnels', { id: '9xyz' })).ok).toBe(false);
    expect(assets.reads).toEqual([Pdb('1tqn'), Pdb('9xyz')]);
  });

  it('is idempotent a source: loaded again, nothing read or added; undone, read again', async () => {
    const { p, assets } = await setup({ [Pdb('1tqn')]: channelsDbAnswer() });
    expect((await run(p, 'sb-ncbr.load-tunnels', { id: '1tqn' })).ok).toBe(true);
    const again = await run(p, 'sb-ncbr.load-tunnels', { id: '1TQN, 1tqn' });
    expect(again.message).toBe('The tunnels of 1TQN are loaded already');
    expect(assets.reads).toEqual([Pdb('1tqn')]);
    expect(shapes(p)).toHaveLength(3);
    expect((await p.commands.run('history.undo', {})).ok).toBe(true);
    await p.settle();
    expect((await run(p, 'sb-ncbr.load-tunnels', { id: '1tqn' })).ok).toBe(true);
    expect(assets.reads).toEqual([Pdb('1tqn'), Pdb('1tqn')]);
    expect(shapes(p)).toHaveLength(3);
  });

  it('ChannelsDB lists none: said, nothing changed; a failed read names ChannelsDB', async () => {
    const { p } = await setup({ [Pdb('1abc')]: noTunnels() });
    const none = await run(p, 'sb-ncbr.load-tunnels', { id: '1abc' });
    expect(none.message).toBe('ChannelsDB lists no tunnels for 1abc');
    expect(shapes(p)).toHaveLength(0);
    const failed = await run(p, 'sb-ncbr.load-tunnels', { id: '9xyz' });
    expect(failed.ok).toBe(false);
    expect(failed.message).toMatch(/ChannelsDB has no tunnels for 9xyz/);
  });

  it('a read the policy refuses says so, with its code (never "no tunnels")', async () => {
    const { p, assets } = await setup({});
    const r = await run(p, 'sb-ncbr.load-tunnels', { source: 'url', url: 'http://example.org/tunnels.json' });
    expect(r.ok).toBe(false);
    expect(r.detail?.code).toMatch(/^struct\.security\./);
    expect(r.message).not.toMatch(/has no tunnels/);
    expect(assets.reads).toEqual([]);
  });

  it('an extended PDB id, typed or the structure’s, is asked by its last four (ChannelsDB refuses the long form)', async () => {
    const { p, assets } = await setup({ [Pdb('1abc')]: channelsDbAnswer(), [Pdb('1tqn')]: channelsDbAnswer() });
    expect((await run(p, 'sb-ncbr.load-tunnels', { id: 'pdb_00001tqn' })).ok).toBe(true);
    const cif = chargesCif().replace('data_CHRG\n_entry.id CHRG', 'data_1ABC\n_entry.id pdb_00001abc');
    expect((await p.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' })).ok).toBe(true);
    await p.settle();
    const structure = p.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
    expect((await run(p, 'sb-ncbr.load-tunnels', { structure })).ok).toBe(true);
    expect(assets.reads).toEqual([Pdb('1tqn'), Pdb('1abc')]);
  });

  it('a structure with a source, an id or a URL beside it: an argument error, nothing read', async () => {
    const { p, assets } = await setup({ [Pdb('1abc')]: channelsDbAnswer() });
    const cif = chargesCif().replace('data_CHRG\n_entry.id CHRG', 'data_1ABC\n_entry.id 1ABC');
    expect((await p.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' })).ok).toBe(true);
    await p.settle();
    const structure = p.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
    for (const extra of [{ source: 'pdb' }, { id: '1tqn' }, { source: 'url', url: 'https://example.org/t.json' }]) {
      const r = await run(p, 'sb-ncbr.load-tunnels', { structure, ...extra });
      expect(r.ok).toBe(false);
      expect(r.detail?.code).toBe('struct.data.invalid');
    }
    expect(assets.reads).toEqual([]);
  });

  it("v5's sources: AlphaFill's models by UniProtKB accession (lower case), several ids, a URL", async () => {
    const af = `${ChannelsDbUrl}/channels/alphafill/q8w3k0`;
    const url = 'https://example.org/tunnels.json';
    const { p, assets } = await setup({
      [af]: channelsDbAnswer(),
      [Pdb('1tqn')]: noTunnels(),
      [url]: channelsDbAnswer(),
    });
    expect((await run(p, 'sb-ncbr.load-tunnels', { source: 'alphafold', id: 'Q8W3K0' })).ok).toBe(true);
    expect((await run(p, 'sb-ncbr.load-tunnels', { source: 'pdb', id: '1tqn, 1tqn' })).ok).toBe(true);
    expect((await run(p, 'sb-ncbr.load-tunnels', { source: 'url', url })).ok).toBe(true);
    expect(assets.reads).toEqual([af, Pdb('1tqn'), url]);
  });

  it("v5's preset on a PDB entry: the automatic look, then the entry's tunnels (one step); elsewhere greyed", async () => {
    const { p, assets } = await setup({ [Pdb('1abc')]: channelsDbAnswer() });
    const cif = chargesCif().replace('data_CHRG\n_entry.id CHRG', 'data_1ABC\n_entry.id 1ABC');
    expect((await p.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' })).ok).toBe(true);
    await p.settle();
    const structure = p.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
    expect(p.models.presets.appliesNow(structure, 'ext:sb-ncbr-tunnels')).toBe(true);
    const before = steps(p);
    const r = await run(p, 'structure.apply-preset', { preset: 'sb-ncbr-preset-structure-tunnels' });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    expect(assets.reads).toEqual([Pdb('1abc')]);
    expect(shapes(p)).toHaveLength(3);
    expect(steps(p)).toBe(before + 1);
    // applied again: the entry's tunnels are there, nothing read, nothing added
    expect((await run(p, 'structure.apply-preset', { preset: 'ext:sb-ncbr-tunnels' })).ok).toBe(true);
    await p.settle();
    expect(assets.reads).toEqual([Pdb('1abc')]);
    expect(shapes(p)).toHaveLength(3);
    await p.dispose();
    const { p: q } = await setup({});
    expect((await q.api.data.loadData({ data: chargesCif(), format: 'mmcif' }, { origin: 'host' })).ok).toBe(true);
    await q.settle();
    const s = q.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
    expect(q.models.presets.appliesNow(s, 'ext:sb-ncbr-tunnels')).toMatch(/PDB entry/);
  });

  it("Home's form: v5's examples its defaults, its values the command's args", () => {
    const v = PD.getDefaultValues(TunnelSourceParams);
    expect(loadArgs(v)).toEqual({ source: 'pdb', id: '1tqn' });
    expect(loadArgs({ ...v, source: 'alphafold' })).toEqual({ source: 'alphafold', id: 'Q8W3K0' });
    expect(loadArgs({ ...v, source: 'url', url: 'https://x/y.json' })).toEqual({
      source: 'url',
      url: 'https://x/y.json',
    });
  });
});
