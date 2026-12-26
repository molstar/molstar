/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */
// @vitest-environment node

import { readFileSync } from 'node:fs';
import { BuiltInParticlesFormats } from '@molstar/engine/state/formats/particles/catalog';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { LoadFilesResult } from '../../../load/types.js';
import { type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import type { SavedFile, SessionOpenReport } from '../../../session/index.js';
import { DefaultStructPluginSpec } from '../../../spec-default.js';
import type { StructFeature } from '../../../spec.js';
import { cellPackCif, picksStar } from '../../../testing.js';
import { ParticlesChunk } from '../index.js';

// The particles come with their first use (plugin › Particles › Loaded at first use), in the default composition: what
// asks for the chunk and what never does, a wait, a failure, a stop, the plugin gone while it loads.

const text = (s: string) => new TextEncoder().encode(s);
const Star = { name: 'picks.star', bytes: text(picksStar(2)) };
const Pdb = {
  name: 'one.pdb',
  bytes: text('ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 10.00           C  \nEND\n'),
};
const cif = () => ({
  name: 'ins1.cif',
  bytes: new Uint8Array(readFileSync(new URL('../../../../../../../data/examples/ins1.cif', import.meta.url))),
});

const make = () => sceneTestPlugin({ features: DefaultStructPluginSpec().features as StructFeature[] });
const roots = (p: SceneTestPlugin) => p.models.scene.roots.value.map((n) => n.kind);
const open = (p: SceneTestPlugin, ...files: { name: string; bytes: Uint8Array }[]) =>
  p.run<LoadFilesResult>('data.load-files', { files });
const save = async (p: SceneTestPlugin) => (await p.run<SavedFile>('session.save', { form: 'archive' })).data!;
const reopen = async (p: SceneTestPlugin, { name, bytes }: SavedFile) =>
  (await p.run<SessionOpenReport>('session.open', { file: { name, bytes } })).data!;

let p: SceneTestPlugin;
const load = vi.spyOn(ParticlesChunk, 'load');
const real = () => import('../engine.js');
/** The chunk held until `go`. */
function held() {
  let go!: () => void;
  const gate = new Promise<void>((r) => (go = r));
  load.mockImplementationOnce(async () => (await gate, real()));
  return go;
}
beforeEach(async () => {
  load.mockReset().mockImplementation(real);
  p = await make();
});
afterEach(async () => {
  await p.dispose();
});

describe('what asks for it', () => {
  it('a structure never does: a PDB, a plain mmCIF, a session of them; the formats are listed as ever', async () => {
    const names = p.engine.dataFormats.options.map(([name]) => name);
    const particles = BuiltInParticlesFormats.map((f) => f.name);
    expect(names.filter((n) => (particles as readonly string[]).includes(n))).toEqual(particles);
    expect(p.models.formats.value.filter((f) => f.category === 'particles')).toHaveLength(particles.length);
    await open(p, Pdb, cif());
    expect(roots(p)).toEqual(['structure', 'structure']);
    const report = await reopen(p, await save(p));
    expect(report).toMatchObject({ placeholders: 0, issues: [] });
    await p.run('particles.list', {});
    expect(load).not.toHaveBeenCalled();
    expect(p.engine.representation.particles.registry.list).toEqual([]);
  });

  it('a particle file does, a CellPack mmCIF by its content; undone and redone; once', async () => {
    await open(p, Star);
    expect(roots(p)).toEqual(['particles']);
    await p.run('history.undo', {});
    expect(roots(p)).toEqual([]);
    await p.run('history.redo', {});
    expect(p.models.particles.value[0]).toMatchObject({ format: 'star', count: 2 });
    expect(p.models.particles.value[0].representations.length).toBeGreaterThan(0);
    await open(p, { name: 'cell.cif', bytes: text(cellPackCif()) });
    expect(roots(p)).toEqual(['particles', 'particles']);
    expect(load).toHaveBeenCalledTimes(1);
  });

  it('a session holding particles does, in a plugin that had none', async () => {
    await open(p, Pdb, Star);
    const file = await save(p);
    await p.dispose();
    p = await make();
    load.mockClear();
    expect(await reopen(p, file)).toMatchObject({ placeholders: 0, issues: [] });
    expect(roots(p)).toEqual(['structure', 'particles']);
    expect(load).toHaveBeenCalledTimes(1);
  });

  it("a snapshot set through the engine does (`engine.state.setSnapshot`), in a plugin that had none; a structure's never", async () => {
    await open(p, Pdb);
    const plain = p.engine.state.getSnapshot({ camera: false, canvas3d: false, canvas3dContext: false });
    await open(p, Star);
    const snapshot = p.engine.state.getSnapshot({ camera: false, canvas3d: false, canvas3dContext: false });
    await p.dispose();
    p = await make();
    load.mockClear();
    await p.engine.state.setSnapshot(plain);
    expect(load).not.toHaveBeenCalled();
    await p.engine.state.setSnapshot(snapshot);
    await p.settle();
    expect(load).toHaveBeenCalledTimes(1);
    expect(p.models.particles.value[0]).toMatchObject({ format: 'star', count: 2 });
    expect(p.models.particles.value[0].representations.length).toBeGreaterThan(0);
  });
});

describe('while it loads', () => {
  it('the load is listed as running by its file’s name from the start, and stops: nothing is made, the next one loads', async () => {
    const go = held();
    const abort = new AbortController();
    const run = p.plugin.commands.run('data.load-files', { files: [Star] }, { signal: abort.signal });
    await vi.waitFor(() => expect(load).toHaveBeenCalled());
    const running = p.models.tasks.list.value.filter((t) => !t.parent);
    expect(running.map((t) => t.label)).toEqual([`Loading ${Star.name}`]);
    abort.abort();
    go();
    expect((await run).ok).toBe(false);
    await p.settle();
    expect(p.engine.state.data.tree.transforms.size).toBe(1);
    await open(p, Star);
    expect(roots(p)).toEqual(['particles']);
  });

  it('the plugin disposed: the load ends, and registers nothing', async () => {
    const go = held();
    const run = p.plugin.commands.run('data.load-data', { data: picksStar(2), format: 'relion_star_particles' });
    await vi.waitFor(() => expect(load).toHaveBeenCalled());
    const { registry } = p.engine.representation.particles;
    const disposed = p.dispose();
    go();
    await disposed;
    expect(await run).toMatchObject({ ok: false });
    expect(registry.list).toEqual([]);
  });
});

describe('it fails', () => {
  it('the load says so, and the same load again fetches it', async () => {
    load.mockRejectedValueOnce(new Error('offline'));
    const r = await p.plugin.commands.run('data.load-files', { files: [Star] });
    expect(JSON.stringify(r)).toContain('offline');
    expect(roots(p)).toEqual([]);
    await open(p, Star);
    expect(roots(p)).toEqual(['particles']);
  });

  it('a session opens without its particles, and says it; opened again, they are there', async () => {
    await open(p, Pdb, Star);
    const file = await save(p);
    await p.dispose();
    p = await make();
    load.mockRejectedValueOnce(new Error('offline'));
    const report = await reopen(p, file);
    expect(report.issues.map((i) => i.code)).toContain('struct.session.late-failed');
    expect(report.placeholders).toBeGreaterThan(0);
    expect(roots(p)).toEqual(['structure']);
    expect(await reopen(p, file)).toMatchObject({ placeholders: 0, issues: [] });
    expect(roots(p)).toEqual(['structure', 'particles']);
  });
});
