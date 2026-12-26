/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin, trackSays } from '@molstar/struct-plugin/testing';
import { afterEach, describe, expect, it } from 'vitest';
import { Dnatco as Dnatco_ } from '../property.js';
import { Dnatco, NtcTrackId } from '../struct-plugin.js';

// DNATCO's Struct* plugin part (the package's `_spec`, Plugin part), lazy, on the default spec: 1BNA as DNATCO
// annotates it (its NtC steps in the file) and 1CRN (a protein, no steps): nothing read but the fixtures.

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

async function setup(name = '1bna_confal_pyramids.cif') {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [Dnatco],
    fixtures: [name],
  });
  const r = await plugin.api.data.loadUrl({ url: `fixture:${name}` }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
  const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
  return { plugin, structure };
}

const run = (p: StructPlugin, id: string, args: object) =>
  p.commands.run(id as never, args as never, { origin: 'person' } as never) as Promise<{
    ok: boolean;
    message?: string;
  }>;
const state = (p: StructPlugin) => p.extensions.list.value.find((e) => e.id === 'dnatco')?.state;
const steps = (p: StructPlugin) => p.models.history.steps.value.length;
const components = (p: StructPlugin, s: string) => p.models.scene.children(s, 'components').value.map((c) => c.label);

describe('DNATCO (Struct* plugin part)', () => {
  it('offers its presets and themes for nucleic acids whose file carries the NtC steps, nothing loaded', async () => {
    const { plugin: p, structure } = await setup();
    const facts = p.models.presets.facts(structure);
    expect(facts.polymerLengths.nucleic).toBeGreaterThan(0);
    expect(facts.categories).toEqual(expect.arrayContaining(['ndb_struct_ntc_step', 'ndb_struct_ntc_step_summary']));
    expect(p.models.presets.appliesNow(structure, 'ext:dnatco-confal-pyramids')).toBe(true);
    expect(p.models.presets.appliesNow(structure, 'ext:dnatco-ntc-tube')).toBe(true);
    // v5's ids resolve
    expect(p.models.presets.get('preset-structure-representation-ntc-tube')?.id).toBe('ext:dnatco-ntc-tube');
    expect(state(p)).toBe('stub');
  });

  it('the NtC track: each step’s class and confal score, the last nucleotide none; none for a protein', async () => {
    const { plugin: p, structure } = await setup();
    const r = await run(p, 'sequence.add-track', { structure, track: NtcTrackId });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    // 1BNA's chain A, its first two steps in the file
    const model = p.models.scene.structureData(structure)!.model;
    const { steps: all } = Dnatco_.getStepsFromCif(
      model,
      Dnatco_.getCifData(model)!.steps,
      Dnatco_.getCifData(model)!.stepsSummary,
    );
    for (const i of [0, 1])
      expect(trackSays(p, NtcTrackId, i)).toEqual({ text: all[i].NtC, note: `confal ${all[i].confal_score}` });
    expect(trackSays(p, NtcTrackId, 11)).toBeUndefined();
    // the 3D label's line: the same words
    await run(p, 'hover.set', { target: { structures: [structure], select: { address: 'A:1' } }, surface: 'sequence' });
    expect((p.models.hover.current.value?.lines ?? []).map((l) => l.text)).toContain(
      `NtC: ${all[0].NtC} (confal ${all[0].confal_score})`,
    );
    await p.dispose();
    const { plugin: q, structure: s } = await setup('1crn.cif');
    expect(q.models.sequence.tracksOf(s).value.map((t) => t.id)).not.toContain(NtcTrackId);
  });

  it('a protein (no steps): the presets greyed with the reason, the commands refused naming why', async () => {
    const { plugin: p, structure } = await setup('1crn.cif');
    expect(p.models.presets.appliesNow(structure, 'ext:dnatco-confal-pyramids')).toMatch(/nucleic acids/);
    const r = await run(p, 'dnatco.show', { structure });
    expect(r.ok).toBe(false);
    expect(r.message).toMatch(/carries no NtC steps/);
  });

  it('shows the confal pyramids and the NtC tube (each a component and a step), idempotent; hides; undone', async () => {
    const { plugin: p, structure } = await setup();
    const before = steps(p);
    const r = await run(p, 'dnatco.show', { structure });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    expect(state(p)).toBe('loaded');
    expect(components(p, structure)).toContain('Confal Pyramids');
    expect(steps(p)).toBe(before + 1);
    expect((await run(p, 'dnatco.show', { structure })).message).toMatch(/already shows/);
    expect(steps(p)).toBe(before + 1);
    expect((await run(p, 'dnatco.show', { structure, kind: 'tube' })).ok).toBe(true);
    await p.settle();
    expect(components(p, structure)).toEqual(expect.arrayContaining(['Confal Pyramids', 'NtC Tube']));
    expect((await run(p, 'dnatco.hide', { structure })).ok).toBe(true);
    await p.settle();
    expect(components(p, structure)).not.toContain('Confal Pyramids');
    expect((await p.commands.run('history.undo', {})).ok).toBe(true);
    await p.settle();
    expect(components(p, structure)).toContain('Confal Pyramids');
  });

  it("v5's preset: the automatic look and the pyramids, one step", async () => {
    const { plugin: p, structure } = await setup();
    const before = steps(p);
    const r = await run(p, 'structure.apply-preset', { preset: 'ext:dnatco-confal-pyramids' });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    expect(steps(p)).toBe(before + 1);
    expect(components(p, structure)).toContain('Confal Pyramids');
    expect(p.models.presets.applied(structure).value?.id).toBe('ext:dnatco-confal-pyramids');
  });

  it('its themes offered where the file carries the steps (the stub), a pick colors by them (the part loads)', async () => {
    const { plugin: p, structure } = await setup();
    const offered = (q: StructPlugin, s: string) =>
      q.models.themes
        .choices({ structures: [s] })
        .filter((t) => t.name === 'confal-pyramids' || t.name === 'ntc-tube')
        .map((t) => t.name);
    expect(offered(p, structure)).toEqual(['confal-pyramids', 'ntc-tube']);
    expect(state(p)).toBe('stub');
    const r = await run(p, 'representation.color-by', { target: 'all', theme: 'ntc-tube' });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    expect(state(p)).toBe('loaded');
    await p.dispose();
    const { plugin: q, structure: s } = await setup('1crn.cif');
    expect(offered(q, s)).toEqual([]);
  });
});
