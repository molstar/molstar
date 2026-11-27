/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { afterAll, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import type { LoadResult } from '../load/types.js';
import { entitiesCif, framesSimularium, picksStar, recordingAssets, testStructPlugin } from '../testing.js';
import { ParticleTileSetFromList, ParticleTilesView } from '@molstar/plugin/state/transforms/particles/tiles';
import type { StructPlugin, StructPluginInternals } from '../plugin.js';
import { Particles } from '../features/particles/index.js';
import { pdbOfUrl, pdbTemplate } from '../features/particles/model.js';
import { DataConfigDefaults } from '../load/config.js';

// A list's targets (plugin › Particles › A list's targets) on 200 picks made in code (one tomogram): from a file, a
// PDB entry (a recorded read) or a URL, by id or name, back to the format's own; a failed one (EC-373); one step each;
// a list's forms read; a representation edited by path. Named apart from the particle suites (the memory rule: those
// run by path), this file is small and runs in the quick lane.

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
    const r = await p.api.particles.setTargets({
      ref,
      targets: [{ target: 0, source: { file: { name: 'p450.cif', bytes } } }],
    });
    expect(r).toMatchObject({ ok: true, result: { changed: true } });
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
    // the same entry again: nothing changes, no step
    expect(same).toMatchObject({ ok: true, result: { changed: false } });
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
    expect(t.error?.code).toBe('struct.data.load-failed');
    expect(p.models.scene.get(ref)?.state).not.toBe('error');
    expect(typesOf(ref)).toEqual(['spacefill']);
    const said = p.models.log.entries.value.slice(issues).filter((e) => e.text === t.error?.message);
    expect(said).toHaveLength(1);
  });

  it('refusals: a target the list lacks, a PDB id that would change its URL, a tiled list', async () => {
    const ref = await loadPicks();
    const missing = await p.api.particles.setTargets({ ref, targets: [{ target: 7, source: { pdb: '1CBS' } }] });
    expect(missing).toMatchObject({ ok: false, detail: { code: 'struct.scene.not-found' } });
    // an id that would change the PDB's URL
    const bad = await p.api.particles.setTargets({ ref, targets: [{ target: 0, source: { pdb: '../x' } }] });
    expect(bad).toMatchObject({ ok: false, detail: { code: 'struct.data.bad-id' } });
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

describe('reads and their failures (the review)', () => {
  const loadFailed = () => p.models.log.entries.value.filter((e) => e.code === 'struct.data.load-failed');
  /** How many times a failure was said (the log merges a repeat into its entry's count). */
  const said = () => loadFailed().reduce((n, e) => n + ((e as { count?: number }).count ?? 1), 0);

  it('a URL the read policy refuses: refused before any read, with its own code and reason', async () => {
    const ref = await loadPicks();
    const reads = assets.reads.length;
    // the private network: read for a person or the host, never for a URL's own origin
    const r = await p.api.particles.setTargets(
      { ref, targets: [{ target: 0, source: { url: 'https://10.0.0.1/t.cif' } }] },
      { origin: 'url' },
    );
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.security.location-refused' } });
    expect((r as { detail?: { data?: { reason?: string } } }).detail?.data?.reason).toBeTruthy();
    expect(assets.reads.length).toBe(reads);
    expect(target(ref).source.kind).toBe('format');
  });

  it("a failed URL's credentials never reach the message or the log; the row keeps it as typed", async () => {
    const ref = await loadPicks();
    const url = 'https://example.org/t.cif?token=SECRET';
    await value(p.api.particles.setTargets({ ref, targets: [{ target: 0, source: { url } }] }));
    await p.settle();
    expect(target(ref)).toMatchObject({ state: 'failed', source: { label: url } });
    expect(target(ref).error?.message).not.toContain('SECRET');
    expect(target(ref).error?.message).toContain('https://example.org/t.cif');
    expect(JSON.stringify(loadFailed().map((e) => e.text))).not.toContain('SECRET');
  });

  it('a failure is said once each time a target turns failed: by the run, by an undo; not again on a re-read', async () => {
    const ref = await loadPicks();
    const before = said();
    await value(
      p.api.particles.setTargets({ ref, targets: [{ target: 0, source: { url: 'https://example.org/gone.cif' } }] }),
    );
    await p.settle();
    expect(said()).toBe(before + 1);
    // the list read again, the target still failed: said already
    await value(p.api.particles.setSource({ ref, params: { particleRadius: 30 } }));
    await p.settle();
    expect(target(ref).state).toBe('failed');
    expect(said()).toBe(before + 1);
    // a file read; an undo turns it failed again: said again
    const bytes = enc.encode(entitiesCif());
    await value(
      p.api.particles.setTargets({ ref, targets: [{ target: 0, source: { file: { name: 'p.cif', bytes } } }] }),
    );
    await p.settle();
    expect(target(ref).state).toBe('ok');
    await p.commands.run('history.undo');
    await p.settle();
    expect(target(ref).state).toBe('failed');
    expect(said()).toBe(before + 2);
  });

  it('back to back: a source then null, a source then another; the second wins', async () => {
    const ref = await loadPicks();
    const bytes = enc.encode(entitiesCif());
    const file = { file: { name: 'p.cif', bytes } };
    const a = p.api.particles.setTargets({ ref, targets: [{ target: 0, source: file }] });
    const b = p.api.particles.setTargets({ ref, targets: [{ target: 0, source: null }] });
    await Promise.all([a, b]);
    await p.settle();
    expect(target(ref)).toMatchObject({ source: { kind: 'format' }, state: 'none' });
    const c = p.api.particles.setTargets({
      ref,
      targets: [{ target: 0, source: { url: 'https://example.org/gone.cif' } }],
    });
    const d = p.api.particles.setTargets({ ref, targets: [{ target: 0, source: file }] });
    await Promise.all([c, d]);
    await p.settle();
    expect(target(ref)).toMatchObject({ source: { kind: 'file', label: 'p.cif' }, state: 'ok' });
  });

  it('the Target representation not made: the run fails whole, no half step (the decorator gone too)', async () => {
    const ref = await loadPicks();
    const before = steps();
    const engine = (p as StructPluginInternals).host.engine;
    const build = engine.build.bind(engine);
    const spy = vi.spyOn(engine, 'build').mockImplementation(() => {
      const b = build();
      const commit = b.commit.bind(b);
      b.commit = (async (...a: Parameters<typeof commit>) => {
        const actions = (
          b as unknown as { state: { actions: { kind: string; transform?: { transformer: { id: string } } }[] } }
        ).state.actions;
        if (actions.some((x) => x.transform?.transformer.id === 'ms-plugin.particles-representation-3d'))
          throw new Error('no representation');
        return commit(...a);
      }) as typeof b.commit;
      return b;
    });
    const bytes = enc.encode(entitiesCif());
    const r = await p.api.particles.setTargets({
      ref,
      targets: [{ target: 0, source: { file: { name: 'p.cif', bytes } } }],
    });
    spy.mockRestore();
    await p.settle();
    expect(r.ok).toBe(false);
    expect(steps()).toBe(before);
    expect(target(ref)).toMatchObject({ source: { kind: 'format' }, state: 'none' });
    expect(typesOf(ref)).toEqual(['spacefill']);
  });

  it("a target read stays ok when the list is read again (its mapping its own, never the format's)", async () => {
    const ref = await loadPicks();
    const bytes = enc.encode(entitiesCif());
    await value(
      p.api.particles.setTargets({ ref, targets: [{ target: 0, source: { file: { name: 'p.cif', bytes } } }] }),
    );
    await value(p.api.particles.setSource({ ref, params: { particleRadius: 30 } }));
    await p.settle();
    expect(target(ref).state).toBe('ok');
  });
});

describe('a file past the data bound', () => {
  it('is refused before it is read (`config.security.bounds.dataFileBytes`)', async () => {
    const small = await testStructPlugin({
      features: [Particles],
      config: { security: { host: 'app', bounds: { dataFileBytes: 64 * 1024 } } },
    });
    try {
      const r = await small.api.data.loadFiles({ files: [{ name: 'picks.star', bytes: enc.encode(picksStar(20)) }] });
      const ref = (r.value as LoadResult).made.find((m) => m.kind === 'particles')!.ref;
      const big = new Uint8Array(64 * 1024 + 1);
      const refused = await small.api.particles.setTargets({
        ref,
        targets: [{ target: 0, source: { file: { name: 'big.cif', bytes: big } } }],
      });
      expect(refused).toMatchObject({ ok: false, detail: { code: 'struct.security.bound-exceeded' } });
    } finally {
      await small.dispose();
    }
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

  it('a Simularium trajectory made in code: a list with frames, its playback in its forms', async () => {
    const r = await value<LoadResult>(
      p.api.data.loadFiles({ files: [{ name: 'fibers.simularium', bytes: enc.encode(framesSimularium(30, 4)) }] }),
    );
    await p.settle();
    const ref = r.made.find((m) => m.kind === 'particles')!.ref;
    expect(row(ref)).toMatchObject({ format: 'simularium', count: 30, frames: { index: 0, count: 4 } });
    expect(row(ref).entities).toBe(3);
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
