/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { afterEach, describe, expect, it } from 'vitest';
import { PdbProvider } from '@molstar/plugin/state/formats/trajectory/pdb';
import { MmcifProvider } from '@molstar/plugin/state/formats/trajectory/mmcif';
import { DataFormatRegistry } from '@molstar/plugin/state/formats/registry';
import type { StructPlugin } from '../../plugin.js';
import type { LazyStructExtension } from '../../spec.js';
import { testStructPlugin } from '../../testing.js';
import { FormatRegistry } from '../registry.js';
import type { StructFormat } from '../types.js';

const example = (name: string) => readFileSync(new URL(`../../../../../../data/examples/${name}`, import.meta.url));
const text = (s: string) => new TextEncoder().encode(s);

/** A lazy part's stub owning the kinemage format (its reader comes with the extension host). */
const Kinemage: StructFormat = { id: 'kin', label: 'Kinemage', category: 'shape', extensions: ['kin'], binary: false };
const LazyKinemage: LazyStructExtension = {
  id: 'kinemage',
  title: 'Kinemage',
  stub: { formats: [Kinemage] },
  load: () => Promise.reject(new Error('not in this test')),
};

/** An engine registry with mmCIF and PDB, as the trajectory feature composes it. */
function engineFormats() {
  const r = new DataFormatRegistry();
  r.add(MmcifProvider);
  r.add(PdbProvider);
  return r;
}

const Session: StructFormat = {
  id: 'molsx',
  label: 'Session archive',
  category: 'session',
  extensions: ['molsx'],
  binary: true,
  command: 'session.open',
};

describe('the format registry', () => {
  it("lists the engine's readers, then the features' formats, then the lazy stubs'", () => {
    const r = new FormatRegistry({
      engine: engineFormats(),
      features: [{ owner: 'session', formats: [Session] }],
      lazy: [{ owner: 'kinemage', formats: [Kinemage] }],
    });
    expect(r.formats.value.map((f) => [f.id, f.owner, f.state, f.category])).toEqual([
      ['mmcif', 'engine', 'built-in', 'structure'],
      ['pdb', 'engine', 'built-in', 'structure'],
      ['molsx', 'session', 'built-in', 'session'],
      ['kin', 'kinemage', 'lazy', 'shape'],
    ]);
    expect(r.get('MMCIF')?.extensions).toEqual(['cif', 'mmcif', 'mcif', 'bcif']);
  });

  it('detects by the format given, then the extension (.gz looked through), then the content', () => {
    const r = new FormatRegistry({ engine: engineFormats(), features: [{ owner: 'session', formats: [Session] }] });
    expect(r.detect({ format: 'pdb', name: 'x.cif' }).id).toBe('pdb');
    expect(r.detect({ format: 'auto', name: '1crn.cif' }).id).toBe('mmcif');
    expect(r.detect({ name: 'https://files.test/1tup.ent.gz?x=1' }).id).toBe('pdb');
    expect(r.detect({ name: 'a.molsx' }).command).toBe('session.open');
    // no extension to go by: the first bytes
    expect(r.detect({ name: 'download', head: text('data_1CRN\n#\n_entry.id 1CRN') }).id).toBe('mmcif');
    expect(r.detect({ head: text('HEADER    PLANT PROTEIN\nATOM      1  N   THR A   1') }).id).toBe('pdb');
    expect(r.detect({ head: example('1cbs_full.bcif').subarray(0, 4096) }).id).toBe('mmcif');
  });

  it('EC-52: an undetectable format fails listing the known formats', () => {
    const r = new FormatRegistry({ engine: engineFormats() });
    const tries = [() => r.detect({ name: 'notes.txt', head: text('hello') }), () => r.detect({ format: 'xyz123' })];
    for (const t of tries) {
      try {
        t();
        expect.unreachable();
      } catch (e) {
        expect(e).toMatchObject({ code: 'struct.data.unknown-format', data: { formats: ['mmcif', 'pdb'] } });
        expect((e as Error).message).toContain('mmcif, pdb');
      }
    }
  });

  it("EC-57: the list is reactive: a lazy owner's formats read `loaded` once it is", () => {
    const r = new FormatRegistry({ engine: engineFormats(), lazy: [{ owner: 'kinemage', formats: [Kinemage] }] });
    const seen: string[] = [];
    const sub = r.formats.subscribe((l) => seen.push(l.find((f) => f.id === 'kin')!.state));
    r.markLoaded('kinemage');
    sub.unsubscribe();
    expect(seen.slice(-1)).toEqual(['loaded']);
    expect(r.detect({ name: 'a.kin' }).state).toBe('loaded');
  });
});

describe('`plugin.models.formats`', () => {
  let p: StructPlugin | undefined;
  afterEach(() => p?.dispose());

  it("lists the composition's readers, the session's files and a lazy part's stub", async () => {
    p = await testStructPlugin({ extensions: [LazyKinemage] });
    const formats = p.models.formats.value;
    expect(formats.find((f) => f.id === 'mmcif')).toMatchObject({ owner: 'engine', state: 'built-in' });
    expect(formats.filter((f) => f.category === 'session').map((f) => f.id)).toEqual([
      'molsj',
      'molsx',
      'molj',
      'molx',
    ]);
    expect(formats.find((f) => f.id === 'kin')).toMatchObject({ owner: 'kinemage', state: 'lazy' });
  });

  it("EC-54: a file of a lazy owner's format waits for its extension: it fails naming the owner, nothing made", async () => {
    p = await testStructPlugin({ extensions: [LazyKinemage] });
    const r = await p.commands.run('data.load-data', { data: '@kinemage 1', format: 'kin' });
    expect(r.ok).toBe(false);
    if (!r.ok) expect(r.detail).toMatchObject({ code: 'struct.data.lazy-format', data: { owner: 'kinemage' } });
    expect(p.models.history.steps.value).toHaveLength(0);
  });
});
