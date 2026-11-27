/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import type { LoadResult } from '../load/types.js';
import { entitiesCif, recordingAssets, testStructPlugin } from '../testing.js';
import { ParticleTileSetFromList, ParticleTilesView } from '@molstar/plugin/state/transforms/particles/tiles';
import type { StructPlugin, StructPluginInternals } from '../plugin.js';
import { Particles } from '../features/particles/index.js';
import { pdbOfUrl, pdbTemplate } from '../features/particles/model.js';
import { DataConfigDefaults } from '../load/config.js';

// A list's targets (plugin › Particles › Targets) on a list of picks made in code (200, one tomogram): from a file, a
// PDB entry (a recorded read) or a URL, by id or name, back to the format's own; a failed one (EC-373); one step each;
// a list's forms read; a representation edited by path. Named apart from the particle suites (the memory rule: those
// run by path), this file is small and runs in the quick lane.

/** A RELION STAR of `n` picks in one tomogram, made in code. */
export function picksStar(n: number): string {
  const lines = [
    'data_optics',
    'loop_',
    '_rlnOpticsGroup #1',
    '_rlnTomoTiltSeriesPixelSize #2',
    '0 10.000000',
    '',
    'data_particles',
    'loop_',
    '_rlnCoordinateX #1',
    '_rlnCoordinateY #2',
    '_rlnCoordinateZ #3',
    '_rlnAngleRot #4',
    '_rlnAngleTilt #5',
    '_rlnAnglePsi #6',
    '_rlnMicrographName #7',
    '_rlnOpticsGroup #8',
  ];
  for (let i = 0; i < n; i++) {
    const x = 20 + (i % 10) * 8;
    const y = 20 + (Math.floor(i / 10) % 10) * 8;
    const z = 20 + Math.floor(i / 100) * 8;
    lines.push(`${x} ${y} ${z} ${(i * 37) % 360} ${(i * 11) % 180} ${(i * 53) % 360} TS_01.mrc 0`);
  }
  return `${lines.join('\n')}\n`;
}

const Bcif = new URL('../../../../../data/examples/1cbs_full.bcif', import.meta.url);
const assets = recordingAssets((url) => (url.endsWith('/1cbs.bcif') ? new Uint8Array(readFileSync(Bcif)) : undefined));

let p: StructPlugin;
beforeAll(async () => {
  // the app's read policy: a URL read through the recorded port (a PDB entry), never the network
  p = await testStructPlugin({ features: [Particles], assets, config: { security: { host: 'app' } } });
});
afterAll(() => p.dispose());
beforeEach(async () => {
  await p.commands.run('session.clear', { confirm: true });
  await p.settle();
});

async function value<T>(r: Promise<{ ok: boolean; value?: unknown; message?: string; detail?: unknown }>) {
  const out = await r;
  if (!out.ok) throw Object.assign(new Error(out.message), { detail: out.detail });
  return out.value as T;
}

const steps = () => p.models.history.steps.value.length;
const row = (ref: string) => p.models.particles.value.find((l) => l.ref === ref)!;
const target = (ref: string) => row(ref).targets[0];
const enc = new TextEncoder();

async function loadPicks() {
  const r = await value<LoadResult>(
    p.api.data.loadFiles({ files: [{ name: 'picks.star', bytes: enc.encode(picksStar(200)) }] }),
  );
  await p.settle();
  return r.made.find((m) => m.kind === 'particles')!.ref;
}

const typesOf = (ref: string) => row(ref).representationInfo.map((r) => r.type);

describe("a list's targets", () => {
  it("a list of picks: one target, the format's own and none standing for it; drawn as spheres", async () => {
    const ref = await loadPicks();
    expect(row(ref)).toMatchObject({ format: 'star', count: 200 });
    expect(row(ref).targets).toHaveLength(1);
    expect(target(ref)).toMatchObject({ source: { kind: 'format' }, state: 'none' });
    expect(typesOf(ref)).toEqual(['spacefill']);
    expect(row(ref).representationInfo[0].colorTheme.label).not.toBe('');
  });

  it('from a file: one step; the target stands for the picks, a Target representation added, the spheres the rest', async () => {
    const ref = await loadPicks();
    const before = steps();
    const bytes = enc.encode(entitiesCif());
    const r = await value<unknown>(
      p.api.particles.setTargets({ ref, targets: [{ target: 0, source: { file: { name: 'p450.cif', bytes } } }] }),
    );
    expect(r).toBeUndefined();
    await p.settle();
    expect(steps()).toBe(before + 1);
    expect(target(ref)).toMatchObject({ source: { kind: 'file', label: 'p450.cif' }, state: 'ok', kind: 'structure' });
    expect(typesOf(ref).sort()).toEqual(['spacefill', 'target']);
    // one node, its decorators plumbing; undo takes it back whole
    expect(p.models.scene.roots.value.map((n) => n.kind)).toEqual(['particles']);
    await p.commands.run('history.undo');
    await p.settle();
    expect(target(ref)).toMatchObject({ source: { kind: 'format' }, state: 'none' });
    expect(typesOf(ref)).toEqual(['spacefill']);
  });

  it("from a PDB entry (by name: a pick's target named by its id) and back to the format's own", async () => {
    const ref = await loadPicks();
    const name = target(ref).name;
    await value(p.api.particles.setTargets({ ref, targets: [{ target: name, source: { pdb: '1cbs' } }] }));
    await p.settle();
    expect(assets.reads.at(-1)).toMatch(/1cbs\.bcif$/);
    expect(target(ref)).toMatchObject({ source: { kind: 'pdb', label: '1CBS' }, state: 'ok' });
    const same = await p.api.particles.setTargets({ ref, targets: [{ target: 0, source: { pdb: '1CBS' } }] });
    expect(same.ok).toBe(true);
    await value(p.api.particles.setTargets({ ref, targets: [{ target: 0, source: null }] }));
    await p.settle();
    expect(target(ref)).toMatchObject({ source: { kind: 'format' }, state: 'none' });
    const none = await p.api.particles.setTargets({ ref, targets: [{ target: 0, source: null }] });
    expect(none).toMatchObject({ ok: true, result: { changed: false } });
  });

  it('a source not read: the target failed with why, said once, the list ok, its particles spheres (EC-373)', async () => {
    const ref = await loadPicks();
    const issues = p.models.log.entries.value.length;
    const r = await p.api.particles.setTargets({
      ref,
      targets: [{ target: 0, source: { url: 'https://example.org/gone.cif' } }],
    });
    expect(r.ok).toBe(true);
    await p.settle();
    const t = target(ref);
    expect(t).toMatchObject({ source: { kind: 'url', label: 'https://example.org/gone.cif' }, state: 'failed' });
    expect(t.error?.code).toBe('struct.particles.target-failed');
    expect(p.models.scene.get(ref)?.state).not.toBe('error');
    expect(typesOf(ref)).toEqual(['spacefill']);
    const said = p.models.log.entries.value.slice(issues).filter((e) => e.text === t.error?.message);
    expect(said).toHaveLength(1);
  });

  it('refusals: a target the list lacks, a PDB id that is none', async () => {
    const ref = await loadPicks();
    const missing = await p.api.particles.setTargets({ ref, targets: [{ target: 7, source: { pdb: '1CBS' } }] });
    expect(missing).toMatchObject({ ok: false, detail: { code: 'struct.particles.no-target' } });
    const bad = await p.api.particles.setTargets({ ref, targets: [{ target: 0, source: { pdb: 'ribosome' } }] });
    expect(bad).toMatchObject({ ok: false, detail: { code: 'struct.particles.bad-pdb-id' } });
    // a list read by tiles (the engine's set and view over it): its targets are its pack's (EC-374)
    const engine = (p as StructPluginInternals).host.engine;
    await engine.build().to(ref).apply(ParticleTileSetFromList, {}).apply(ParticleTilesView, {}).commit();
    await p.settle();
    const tiled = await p.api.particles.setTargets({ ref, targets: [{ target: 0, source: { pdb: '1CBS' } }] });
    expect(tiled).toMatchObject({ ok: false, detail: { code: 'struct.particles.targets-blocked' } });
    const forms = await value<{ tiles?: object }>(p.api.particles.readList({ ref }));
    expect(forms.tiles).toEqual({
      follow: true,
      budget: expect.any(Number),
      maxParticles: expect.any(Number),
      occlusion: expect.any(Boolean),
    });
  });
});

describe("a list's forms and a representation by path", () => {
  it("read-list: the source form (the reader's params and definition), the playback; no tiles for a whole list", async () => {
    const ref = await loadPicks();
    const forms = await value<{
      source: { params: Record<string, unknown>; definition: object };
      tiles?: object;
      playback: object;
    }>(p.api.particles.readList({ ref }));
    expect(forms.source.definition).toHaveProperty('particleRadius');
    expect(forms.source.params).toHaveProperty('particleRadius');
    expect(forms.tiles).toBeUndefined();
    expect(forms.playback).toEqual({ mode: 'loop', secondsPerPass: 5 });
  });

  it('set-representation by path: one param, one step; the same again changes nothing', async () => {
    const ref = await loadPicks();
    const repr = row(ref).representations[0];
    const before = steps();
    await value(p.api.particles.setRepresentation({ ref: repr, path: 'colorTheme.name', value: 'uniform' }));
    await p.settle();
    expect(steps()).toBe(before + 1);
    expect(row(ref).representationInfo[0].colorTheme.name).toBe('uniform');
    expect(row(ref).representationInfo[0].color).toBeTypeOf('number');
    const same = await p.api.particles.setRepresentation({ ref: repr, path: 'colorTheme.name', value: 'uniform' });
    expect(same).toMatchObject({ ok: true, result: { changed: false } });
  });

  it("the PDB source's URLs read back as entries, by the provider's template", () => {
    const config = DataConfigDefaults();
    const pdbe = pdbTemplate(config);
    expect(pdbOfUrl('https://www.ebi.ac.uk/pdbe/entry-files/download/4v4q.bcif', pdbe)).toBe('4V4Q');
    expect(pdbOfUrl('https://example.org/4v4q.cif', pdbe)).toBeUndefined();
    const rcsb = pdbTemplate({ ...config, data: { ...config.data, providers: { pdb: 'rcsb' } } });
    expect(pdbOfUrl('https://models.rcsb.org/4V4Q.bcif', rcsb)).toBe('4V4Q');
  });
});
