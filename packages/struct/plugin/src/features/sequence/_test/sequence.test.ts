/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The sequence feature (plugin › Sequence) in Node, no DOM: the lazy viewer, the structure described and linked both
// ways on a multi-chain fixture (1TUP: three protein chains, two DNA strands), the table built once per structure and
// rebound by a trajectory's frames, SeqViewSpec loading (JSON and `.seqx` with its structure), and Seq*'s edits on the
// plugin's one stack.

import { readFileSync } from 'node:fs';
import { printJson } from '@molstar/core/repr/codecs/json';
import { zip } from '@molstar/core/util/zip/zip';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { ModifiersKeys } from '@molstar/core/util/input/input-observer';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { StructureProperties } from '@molstar/model/model/structure/structure/properties';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import {
  createSeqSpec,
  DefaultSyncLimits,
  location,
  type SeqViewer,
  structureFacts,
} from '@molstar/seq-viewer/headless';
import { afterEach, describe, expect, it, vi } from 'vitest';
import type { LoadResult } from '../../../load/types.js';
import type { StructPlugin, StructPluginInternals } from '../../../plugin.js';
import { DefaultStructPluginConfig } from '../../../config.js';
import type { StructTargetReader } from '../../../selection/reader.js';
import { testStructPlugin } from '../../../testing.js';
import { Focus } from '../../focus/index.js';
import { Hover } from '../../hover/index.js';
import { Selection } from '../../selection/index.js';
import { Trajectory } from '../../trajectory/index.js';
import { DescribedComplex, LinkTableCounts } from '../describe.js';
import { Sequence } from '../index.js';
import { MarkChannels, RuntimeCounts } from '../runtime.js';

const Examples = new URL('../../../../../../../data/examples/', import.meta.url);
const bytesOf = (name: string) => new Uint8Array(readFileSync(new URL(name, Examples)));
const file = (name: string) => ({ name: name.split('/').pop()!, bytes: bytesOf(name) });

let p: StructPluginInternals | undefined;
/** Lets a held chunk arrive: a dispose waits for the runs in flight. */
let release: (() => void) | undefined;
afterEach(async () => {
  release?.();
  release = undefined;
  vi.useRealTimers();
  await p?.dispose();
  p = undefined;
});

async function make(extra: { trajectory?: boolean } = {}) {
  p = (await testStructPlugin({
    features: [Selection, Focus, Hover, ...(extra.trajectory ? [Trajectory] : []), Sequence],
  })) as StructPluginInternals;
  return p;
}

async function ok<T>(r: Promise<{ ok: boolean; value?: unknown; message?: string }>): Promise<T> {
  const out = await r;
  if (!out.ok) throw new Error(out.message);
  return out.value as T;
}

async function load1tup(q: StructPlugin) {
  const r = await ok<LoadResult>(q.commands.run('data.load-files', { files: [file('1tup.bcif')] }));
  await q.settle();
  return r.structures[0];
}

const reader = (q: StructPlugin) => q.targets as StructTargetReader;
/** The complexes a viewer's spec declares. */
const complexesIn = (v: SeqViewer) =>
  (v.spec.root.value.children ?? []).flatMap((d) => (d.children ?? []).filter((c) => c.kind === 'complex'));
const viewerOf = (q: StructPlugin) => q.models.sequence.current as SeqViewer;
const factsOf = (v: SeqViewer, complex = DescribedComplex) => {
  const model = v.spec.model.value;
  return structureFacts({ model, overlay: v.store.currentOverlay(model) }, complex)!;
};
/** The described protein chains, longest first. */
const proteins = (v: SeqViewer) => [...factsOf(v).units].sort((x, y) => (y.length ?? 0) - (x.length ?? 0));
const chainOf = (u: Structure['units'][number]) =>
  u.model.atomicHierarchy.chains.label_asym_id.value(u.chainIndex[u.elements[0]]);
const structureOf = (q: StructPlugin, ref: string) => q.models.scene.structureData(ref) as Structure;

/** The engine's hover of one atom: what the canvas sends. */
function hoverAtom(q: StructPluginInternals, structure: Structure, unit: number, index: number) {
  const u = structure.units[unit];
  const loci = StructureElement.Loci(structure, [{ unit: u, indices: [index] as never }]);
  q.host.engine.behaviors.interaction.hover.next({
    current: { loci: StructureElement.Loci(structure, [{ unit: u, indices: loci.elements[0].indices }]) },
    buttons: 0,
    button: 0,
    modifiers: ModifiersKeys.None,
  });
}

/** label_asym_id and label_seq_id of a loci's first atom. */
function firstResidue(l: StructureElement.Loci) {
  const loc = StructureElement.Loci.getFirstLocation(l)!;
  return [StructureProperties.chain.label_asym_id(loc), StructureProperties.residue.label_seq_id(loc)];
}

describe('the sequence feature', () => {
  it('makes no viewer until used; a load shows its structure (the follow behavior), its chains described', async () => {
    const q = await make();
    expect(q.models.sequence.current).toBeUndefined();
    const ref = await load1tup(q);
    expect(q.models.sequence.structure.value).toBe(ref);
    expect(q.models.sequence.source.value).toBe('structure');
    const v = viewerOf(q);
    const facts = factsOf(v);
    // 1TUP's polymer chains: two DNA strands and three protein chains, each a unit with its label_asym_id
    expect(facts.units.map((u) => u.chain)).toEqual(['A', 'B', 'C', 'D', 'E']);
    expect(facts.units.every((u) => u.kind === 'polymer' && u.observed.length >= 2)).toBe(true);
    expect(q.models.sequence.wholeChains.value).toBe(false);
  });

  it('an earlier show that ends after a later one never takes the band back (a show’s generation)', async () => {
    const q = await make();
    const a = await load1tup(q);
    const b = (await ok<LoadResult>(q.commands.run('data.load-files', { files: [file('1crn.cif')] }))).structures[0];
    await q.settle();
    const runtime = (q.models.sequence as unknown as { runtime: { show(ref: string): Promise<void> } }).runtime;
    const viewer = viewerOf(q);
    // the first show's sources open late: its load set the root at once, its await ends after the second show's
    let release!: () => void;
    const late = new Promise<void>((r) => (release = r));
    const load = viewer.load.bind(viewer);
    const spy = vi.spyOn(viewer, 'load').mockImplementationOnce((...args: Parameters<SeqViewer['load']>) => {
      const opened = load(...args);
      return late.then(() => opened);
    });
    const first = runtime.show(a);
    await runtime.show(b);
    expect(q.models.sequence.structure.value).toBe(b);
    release();
    await first;
    await q.settle();
    spy.mockRestore();
    // the band shows what was shown last: the second's structure
    expect(q.models.sequence.structure.value).toBe(b);
    expect(complexesIn(viewer)).toHaveLength(1);
  });

  it('links hover both ways: the band lights 3D through `hover.set`, a 3D hover lights the band', async () => {
    const q = await make();
    const ref = await load1tup(q);
    const v = viewerOf(q);
    const [a, b] = proteins(v);
    const at = a.observed[0] + 10;
    // the band: a modeled position of a protein chain lights its residue (label_seq_id: position + 1)
    v.hover.setLocation(location({ parts: [{ system: a.address, ranges: [at, at + 1] }] }), { band: true });
    await q.settle();
    const lit = q.models.hover.on('sequence').value;
    expect(lit?.target).toBeDefined();
    const l = reader(q).resolveLoci(lit!.target!).loci.get(ref)!;
    expect(firstResidue(l)).toEqual([a.chain, at + 1]);
    // 3D: an atom of another chain lights its residue in the band
    const s = structureOf(q, ref);
    const unit = s.units.findIndex((u) => chainOf(u) === b.chain);
    hoverAtom(q, s, unit, 0);
    await q.settle();
    const u = s.units[unit];
    const seqId = u.model.atomicHierarchy.residues.label_seq_id.value(u.residueIndex[u.elements[0]]);
    const shown = v.hover.location();
    expect(shown?.parts.map((p) => [p.system, [...p.ranges]])).toEqual([[b.address, [seqId - 1, seqId]]]);
    // what an open menu is about stays lit over the hover, and gives it back
    const parts = () => v.hover.location()?.parts.map((p) => [p.system, [...p.ranges]]) ?? [];
    const target = { structures: [ref], select: { address: `label:${a.chain}:${at + 1}` } };
    await q.commands.run('highlight.set', { channel: 'menu', target });
    expect(parts()).toEqual([[a.address, [at, at + 1]]]);
    hoverAtom(q, s, unit, 9);
    await q.settle();
    expect(parts()).toEqual([[a.address, [at, at + 1]]]);
    await q.commands.run('highlight.clear', { channel: 'menu' });
    expect(parts()[0]?.[0]).toBe(b.address);
  });

  it('a hover that stands when the link is made is lit on the band', async () => {
    const q = await make();
    const ref = await load1tup(q);
    const other = await load1tup(q);
    await q.commands.run('sequence.show', { structure: other });
    await q.settle();
    const v = viewerOf(q);
    await q.commands.run('hover.set', { target: `@${ref}: label:C:20`, surface: 'command' });
    expect(v.hover.location()).toBeUndefined();
    await q.commands.run('sequence.show', { structure: ref });
    await q.settle();
    const c = v.view.resolved.value!.sections[0].blocks!.find((b) => b.label === 'C')!.axis.system;
    expect(v.hover.location()?.parts.map((x) => [x.system, [...x.ranges]])).toEqual([[c, [19, 20]]]);
  });

  it("lights the marks (a PAE box's ranges) on their channels in the look's tones, the primary where both", async () => {
    const q = await make();
    const ref = await load1tup(q);
    const v = viewerOf(q);
    const [a] = proteins(v);
    const target = (address: string) => ({ structures: [ref], select: { address } });
    await q.commands.run('highlight.mark', { owner: 'pae', target: target(`${a.chain}:110-130`) });
    await q.commands.run('highlight.mark', {
      owner: 'pae',
      target: target(`${a.chain}:120-150`),
      tone: 'secondary',
    });
    await q.settle();
    const ranges = (channel: string) => v.highlight.get(channel)?.shown.parts.map((x) => [x.system, [...x.ranges]]);
    const primary = ranges(MarkChannels.primary)!;
    const secondary = ranges(MarkChannels.secondary)!;
    // one chain's residues (the address's chain, one unit of the described complex)
    expect(primary).toHaveLength(1);
    expect(secondary.map(([s]) => s)).toEqual([primary[0][0]]);
    // 110-130 and 120-150: the secondary only past the primary's end
    const [p0, p1] = primary[0][1] as number[];
    const [s0, s1] = secondary[0][1] as number[];
    expect(p1 - p0).toBe(21);
    expect(s0).toBe(p1);
    expect(s1 - p0).toBe(41);
    // in the look's tones (the engine's defaults), following a change of the look
    expect(v.highlight.get(MarkChannels.primary)?.color).toBe('#c026d3');
    expect(v.highlight.get(MarkChannels.secondary)?.color).toBe('#8d6e63');
    // named in the band's legend
    expect(v.highlight.get(MarkChannels.primary)?.label).toBe('Marked (primary)');
    expect(v.highlight.get(MarkChannels.secondary)?.label).toBe('Marked (secondary)');
    await q.commands.run('canvas.set', {
      look: { marking: { markPrimaryColor: 0x22aa44, markSecondaryColor: 0x3366ff } },
    });
    await q.settle();
    expect(v.highlight.get(MarkChannels.primary)?.color).toBe('#22aa44');
    expect(v.highlight.get(MarkChannels.secondary)?.color).toBe('#3366ff');
    // an owner's name for a range is the legend's label (the tone it has none for keeps the generic one)
    await q.commands.run('highlight.mark', {
      owner: 'pae',
      target: target(`${a.chain}:120-150`),
      tone: 'secondary',
      name: 'Scored range',
    });
    await q.settle();
    expect(v.highlight.get(MarkChannels.primary)?.label).toBe('Marked (primary)');
    expect(v.highlight.get(MarkChannels.secondary)?.label).toBe('Scored range');
    // another owner's mark of the tone under another name: the loci are both owners', so the label is the generic one
    await q.commands.run('highlight.mark', {
      owner: 'other',
      target: target(`${a.chain}:200-210`),
      tone: 'secondary',
      name: 'Other range',
    });
    await q.settle();
    expect(v.highlight.get(MarkChannels.secondary)?.label).toBe('Marked (secondary)');
    await q.commands.run('highlight.unmark', { owner: 'other' });
    await q.commands.run('highlight.unmark', { owner: 'pae' });
    await q.settle();
    expect(v.highlight.get(MarkChannels.primary)).toBeUndefined();
    expect(v.highlight.get(MarkChannels.secondary)).toBeUndefined();
  });

  it('links selection both ways and focus out; the band’s own selection never comes back', async () => {
    const q = await make();
    const ref = await load1tup(q);
    const v = viewerOf(q);
    const [a, b] = proteins(v);
    // the band to 3D first, while no frame of Seq*'s is pending: one message a frame, on the frame lane's timer in
    // Node (`@molstar/ui`'s `DomHost`), faked here (no real timers)
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    const at = a.observed[0] + 30;
    const band = location({ parts: [{ system: a.address, ranges: [at, at + 3] }] });
    v.selection.set({ ...v.selection.value.value, location: band, shown: band });
    // a drag moves it every event: still one message
    v.selection.set({ ...v.selection.value.value, location: band, shown: band });
    expect(vi.getTimerCount()).toBe(1);
    vi.advanceTimersByTime(20);
    vi.useRealTimers();
    await q.settle();
    const loci = q.models.selection.lociOf(ref)!;
    expect(firstResidue(loci)).toEqual([a.chain, at + 1]);
    // back from the plugin, the band's own selection is not set again
    expect(v.selection.value.value.shown).toBe(band);
    // 3D to the band: five residues of a chain by label numbering
    const from = b.observed[0] + 20;
    const address = `${b.chain}:${from + 1}-${from + 5}`;
    await ok(q.commands.run('selection.set', { target: { select: { address, numbering: 'label' } } }));
    await q.settle();
    const sel = v.selection.value.value.shown;
    expect(sel.parts.map((p) => [p.system, [...p.ranges]])).toEqual([[b.address, [from, from + 5]]]);
    // focus out: a jump to a Location focuses it in 3D
    v.addresses.focusLocation(location({ parts: [{ system: a.address, ranges: [at + 5, at + 7] }] }));
    await q.settle();
    expect(q.models.focus.structure.value).toBe(ref);
    const focused = reader(q).resolveLoci(q.models.focus.current.value!.target).loci.get(ref)!;
    expect(firstResidue(focused)).toEqual([a.chain, at + 6]);
  });

  describe('asked again while its chunk loads', () => {
    /** A structure loaded with the band's show of it waiting for the chunk; `open` lets the chunk arrive. */
    async function held() {
      const q = await make();
      const drawn: unknown[] = [];
      q.models.sequence.structure.listen((v) => void drawn.push(v));
      const model = q.models.sequence as unknown as { make(): Promise<unknown> };
      const make0 = model.make.bind(model);
      let open!: () => void;
      const gate = new Promise<void>((r) => (open = release = r));
      vi.spyOn(model, 'make').mockImplementation(() => gate.then(make0));
      const loaded = await ok<LoadResult>(q.commands.run('data.load-files', { files: [file('1tup.bcif')] }));
      const ref = loaded.structures[0];
      return { q, ref, drawn, open };
    }
    const show = (q: StructPlugin, structure: string | null) => q.commands.run('sequence.show', { structure });

    it('hidden: it answers at once and the band never appears', async () => {
      const { q, drawn, open } = await held();
      const r = await show(q, null);
      open();
      await q.settle();
      expect(drawn).toEqual([]);
      expect([r.ok, r.result?.changed]).toEqual([true, true]);
      expect(q.models.sequence.asked.value).toBeUndefined();
    });

    it('hidden, then shown: shown once, and what waited first says it did nothing', async () => {
      const { q, ref, drawn, open } = await held();
      const first = show(q, ref);
      await show(q, null);
      const last = show(q, ref);
      open();
      expect([(await first).result?.changed, (await last).result?.changed]).toEqual([false, true]);
      await q.settle();
      expect(drawn).toEqual([ref]);
    });

    it('shown, hidden, shown with no wait between: shown', async () => {
      const { q, ref, open } = await held();
      open();
      await q.settle();
      await Promise.all([show(q, null), show(q, ref)]);
      expect(q.models.sequence.structure.value).toBe(ref);
      await Promise.all([show(q, ref), show(q, null)]);
      expect(q.models.sequence.structure.value).toBeUndefined();
      expect(q.models.sequence.asked.value).toBeUndefined();
    });
  });

  it('a focus eases the band over the camera’s time, there and back; a cut under the device’s reduced motion', async () => {
    const q = await make();
    await load1tup(q);
    const v = viewerOf(q);
    v.resize(1000);
    await v.settle();
    const [a] = proteins(v);
    const { address } = v.view.resolved.value!.sections[0];
    const drawn = () => v.drawnViewports[address].end - v.drawnViewports[address].start;
    const going = () => v.view.get(address)!.end - v.view.get(address)!.start;
    const target = { select: { address: `${a.chain}:${a.observed[0] + 11}`, numbering: 'label' } };
    expect(v.config.view.jumpMs).toBe(q.config.camera.transition.durationMs);
    v.draw();
    const whole = drawn();
    await ok(q.commands.run('focus.set', { target }));
    expect([v.moving, going() < whole / 2]).toEqual([true, true]);
    v.draw();
    expect(drawn()).toBeGreaterThan(going() * 1.5);
    await vi.waitFor(() => expect(v.moving).toBe(false));
    v.draw();
    expect(drawn()).toBeCloseTo(going());
    await ok(q.commands.run('focus.clear', {}));
    expect([v.moving, going()]).toEqual([true, whole]);
    await vi.waitFor(() => expect(v.moving).toBe(false));
    v.draw();
    await ok(q.commands.run('settings.set', { area: 'device', values: { reducedMotion: true } }));
    await ok(q.commands.run('focus.set', { target }));
    expect([v.moving, going() < whole / 2]).toEqual([false, true]);
  });

  it('another structure’s band is a cut to it, also where a focus is there: never a sweep from the last one’s window', async () => {
    const q = await make();
    const a = await load1tup(q);
    const b = (await ok<LoadResult>(q.commands.run('data.load-files', { files: [file('1crn.cif')] }))).structures[0];
    await ok(q.commands.run('sequence.show', { structure: a }));
    const v = viewerOf(q);
    v.resize(1000);
    await v.settle();
    v.draw();
    const { address } = v.view.resolved.value!.sections[0];
    await ok(
      q.commands.run('focus.set', { target: { select: { address: 'E:120', numbering: 'label' }, structures: [a] } }),
    );
    await vi.waitFor(() => expect(v.moving).toBe(false));
    await ok(q.commands.run('sequence.show', { structure: b }));
    v.draw();
    await ok(q.commands.run('sequence.show', { structure: a }));
    v.draw();
    const at = v.view.get(address)!;
    expect(at.end - at.start).toBeLessThan(100);
    expect([v.moving, v.drawnViewports[address].start]).toEqual([false, at.start]);
  });

  it('a focus cleared returns the band to where it was; one that moved off the structure too; one lost moves nothing', async () => {
    const q = await make();
    const ref = await load1tup(q);
    const v = viewerOf(q);
    v.resize(1000);
    await v.settle();
    const [a] = proteins(v);
    const section = v.view.resolved.value!.sections[0].address;
    const range = () => {
      const r = v.view.get(section)!;
      return [r.start, r.end];
    };
    const focus = async (i: number) => {
      const n = a.observed[0] + i;
      await ok(
        q.commands.run('focus.set', { target: { select: { address: `${a.chain}:${n + 1}`, numbering: 'label' } } }),
      );
    };
    v.view.setRange(section, 20, 400);
    const before = range();
    await focus(10);
    await focus(120);
    expect(range()).not.toEqual(before);
    await ok(q.commands.run('focus.clear', {}));
    expect(range()).toEqual(before);
    // back in the band focuses nothing again in 3D
    v.view.back();
    await q.settle();
    expect(q.models.focus.current.value).toBeUndefined();
    expect(range()).toEqual(before);
    // moved by hand since: kept
    await focus(10);
    v.view.pan(section, 7);
    const moved = range();
    await ok(q.commands.run('focus.escape', {}));
    expect(range()).toEqual(moved);
    // lost with its structure's version (a switch): nothing moves, then or later
    await focus(120);
    const at = range();
    const state = q.models.focus.state!;
    q.models.focus.set({ ...state, versions: [{ models: [] } as never] }, () => 'switched');
    q.models.focus.clear(state.target);
    expect(range()).toEqual(at);
    // moved to another structure: a clear for this one
    v.view.setRange(section, 20, 400);
    await focus(10);
    q.models.focus.set({ ...state, structure: 'other' as never, structures: ['other' as never] }, () => 'other');
    expect(range()).toEqual(before);
    expect(q.models.sequence.structure.value).toBe(ref);
  });

  it('a focus in a structure the band does not show turns the band to it and zooms it', async () => {
    const q = await make();
    const a = await load1tup(q);
    const b = (await ok<LoadResult>(q.commands.run('data.load-files', { files: [file('1crn.cif')] }))).structures[0];
    await q.settle();
    await ok(q.commands.run('sequence.show', { structure: a }));
    await q.settle();
    const v = viewerOf(q);
    v.resize(400);
    await v.settle();
    await ok(q.commands.run('focus.set', { target: { structures: [b], select: { address: 'A:20' } } }));
    await q.settle();
    await v.settle();
    expect(q.models.sequence.structure.value).toBe(b);
    const range = () => {
      const r = v.view.get(v.view.resolved.value!.sections[0].address)!;
      return r.end - r.start;
    };
    expect(range()).toBeLessThan(30);
    await ok(q.commands.run('focus.clear', {}));
    expect(range()).toBe(46);
  });

  it('a structure loaded while focused: the focus stays, and its end returns the band', async () => {
    const q = await make();
    const crn = (await ok<LoadResult>(q.commands.run('data.load-files', { files: [file('1crn.cif')] }))).structures[0];
    await q.settle();
    const v = viewerOf(q);
    v.resize(400);
    await v.settle();
    const range = () => {
      const r = v.view.get(v.view.resolved.value!.sections[0].address)!;
      return Math.round(r.end - r.start);
    };
    await ok(q.commands.run('focus.set', { target: { structures: [crn], select: { address: 'A:20' } } }));
    expect(range()).toBeLessThan(30);
    await load1tup(q);
    await v.settle();
    expect(q.models.focus.current.value).toBeDefined();
    // the band shows the one loaded, whole: the zoom was the other's
    expect(q.models.sequence.structure.value).not.toBe(crn);
    expect(range()).toBeGreaterThan(20);
    // shown again: at its focus, whose end returns it
    await ok(q.commands.run('sequence.show', { structure: crn }));
    await q.settle();
    expect(range()).toBeLessThan(30);
    await ok(q.commands.run('focus.clear', {}));
    expect(range()).toBe(46);
  });

  it('a Seq* edit is a step of the plugin’s stack: undone by `history.undo`, redone by `history.redo`', async () => {
    const q = await make();
    await load1tup(q);
    const v = viewerOf(q);
    const at = ['views', 'main', 'structure', 'letters'];
    const before = v.spec.revision.value;
    const steps = q.models.history.steps.value.length;
    const o = await v.spec.patch('Taller letters', { ops: [{ op: 'set', at, key: 'height', value: 48 }] });
    expect(o.ok && o.changed).toBe(true);
    const edited = v.spec.revision.value;
    expect(edited).not.toBe(before);
    expect(q.models.history.steps.value.length).toBe(steps + 1);
    expect(q.models.history.steps.value[0].label).toBe('Taller letters');
    await ok(q.commands.run('history.undo', {}));
    expect(v.spec.revision.value).toBe(before);
    await ok(q.commands.run('history.redo', {}));
    expect(v.spec.revision.value).toBe(edited);
    // a refused patch is no step, and the spec stays
    const bad = await v.spec.patch('Nothing there', {
      ops: [{ op: 'set', at: ['views', 'nope'], key: 'height', value: 1 }],
    });
    expect(bad.ok).toBe(false);
    expect(v.spec.revision.value).toBe(edited);
    expect(q.models.history.steps.value.length).toBe(steps + 1);
    const codes = (q as StructPluginInternals).log.entries.value.map((e) => e.code);
    expect(codes.some((c) => c === 'struct.sequence.edit-refused')).toBe(true);
  });

  it('a whole root the plugin sets (a structure shown, an undo of a load) never invalidates the history', async () => {
    const q = await make();
    await load1tup(q);
    await ok(q.commands.run('data.load-files', { files: [file('1crn.cif')] }));
    await q.settle();
    const v = viewerOf(q);
    expect(factsOf(v).units.map((u) => u.chain)).toEqual(['A']);
    await ok(q.commands.run('history.undo', {}));
    await q.settle();
    // the band as it was before the load: 1TUP's chains, and the history still safe
    expect(factsOf(v).units).toHaveLength(5);
    expect((await q.commands.run('history.redo', {})).ok).toBe(true);
  });

  it('the link table is built once per structure; a trajectory frame rebinds it, never rebuilds (F-SEQ-7)', async () => {
    const q = await make({ trajectory: true });
    const r = await ok<LoadResult>(
      q.commands.run('data.load-trajectory', {
        model: { file: file('trajectory/protein.pdb') },
        coordinates: { file: file('trajectory/protein.dcd') },
      }),
    );
    await q.settle();
    const ref = r.structures[0];
    expect(q.models.sequence.structure.value).toBe(ref);
    const built = LinkTableCounts.built;
    const rebound = LinkTableCounts.rebound;
    const doc = viewerOf(q).spec.revision.value;
    for (const frame of [1, 2, 3]) {
      await ok(q.commands.run('trajectory.set-frame', { structure: ref, frame }));
      await q.settle();
    }
    expect(LinkTableCounts.built).toBe(built);
    expect(LinkTableCounts.rebound - rebound).toBeGreaterThanOrEqual(1);
    // the document is kept: no new root a frame
    expect(viewerOf(q).spec.revision.value).toBe(doc);
  });

  it('past `config.sequence.syncLimits.residues` the link lights whole chains', async () => {
    p = (await testStructPlugin({
      features: [Selection, Focus, Hover, Sequence],
      config: { sequence: { syncLimits: { residues: 100 } } },
    })) as StructPluginInternals;
    const q = p;
    const ref = await load1tup(q);
    expect(q.models.sequence.wholeChains.value).toBe(true);
    const v = viewerOf(q);
    const [a] = proteins(v);
    const at = a.observed[0] + 10;
    v.hover.setLocation(location({ parts: [{ system: a.address, ranges: [at, at + 1] }] }), { band: true });
    await q.settle();
    const l = reader(q).resolveLoci(q.models.hover.on('sequence').value!.target!).loci.get(ref)!;
    // the whole chain's modeled residues, not one
    expect(StructureElement.Loci.size(l)).toBeGreaterThan(1000);
  });

  it('an undo keeps the band on the structure shown now (show A, a scene commit, show B, undo: B)', async () => {
    const q = await make();
    const a = await load1tup(q);
    const b = (await ok<LoadResult>(q.commands.run('data.load-files', { files: [file('1crn.cif')] }))).structures[0];
    await q.settle();
    await ok(q.commands.run('sequence.show', { structure: a }));
    await ok(q.commands.run('scene.set-visibility', { node: a, visible: false }));
    await ok(q.commands.run('sequence.show', { structure: b }));
    await ok(q.commands.run('history.undo', {}));
    await q.settle();
    expect(q.models.sequence.structure.value).toBe(b);
    expect(factsOf(viewerOf(q)).units.map((u) => u.chain)).toEqual(['A']);
  });

  it('a load redone shows what it did when it ran; an undone removal moves no band', async () => {
    const q = await make();
    const a = await load1tup(q);
    const shown = () => q.models.sequence.structure.value;
    const b = (await ok<LoadResult>(q.commands.run('data.load-files', { files: [file('1crn.cif')] }))).structures[0];
    await q.settle();
    expect(shown()).toBe(b);
    const move = async (id: 'history.undo' | 'history.redo') => {
      await ok(q.commands.run(id, {}));
      await q.settle();
      return shown();
    };
    expect(await move('history.undo')).toBe(a);
    expect(await move('history.redo')).toBe(b);
    // both loads undone, then both redone at once: the later one's
    const [, first] = q.models.history.steps.value;
    const last = q.models.history.steps.value[0].id;
    expect(first).toBeDefined();
    await ok(q.commands.run('history.go', { step: 0 }));
    await q.settle();
    expect(shown()).toBeUndefined();
    await ok(q.commands.run('history.go', { step: last }));
    await q.settle();
    expect(shown()).toBe(b);
    // a removal undone is no load: the band stays where the person put it
    await ok(q.commands.run('sequence.show', { structure: a }));
    await ok(q.commands.run('structure.remove', { structure: b }));
    expect(await move('history.undo')).toBe(a);
  });

  it('a load redone moves no band once loads are not followed', async () => {
    for (const off of [
      ['behavior.update', { params: { load: false } }],
      ['behavior.set-enabled', { on: false }],
    ] as const) {
      const q = await make();
      const a = await load1tup(q);
      await ok(q.commands.run('data.load-files', { files: [file('1crn.cif')] }));
      await q.settle();
      await ok(q.commands.run('history.undo', {}));
      await ok(q.commands.run(off[0] as never, { id: 'sequence.behavior.follow', ...off[1] } as never));
      await ok(q.commands.run('history.redo', {}));
      await q.settle();
      expect(q.models.sequence.structure.value).toBe(a);
    }
  });

  it('a structure removed clears the band; showing it is refused; undo shows it again, redo clears it', async () => {
    const q = await make();
    const ref = await load1tup(q);
    await ok(q.commands.run('structure.remove', { structure: ref }));
    await q.settle();
    expect(q.models.sequence.structure.value).toBeUndefined();
    expect(complexesIn(viewerOf(q))).toEqual([]);
    const gone = await q.commands.run('sequence.show', { structure: ref });
    expect(gone.ok).toBe(false);
    expect((gone as { detail?: { code?: string } }).detail?.code).toBe('struct.scene.not-found');
    await ok(q.commands.run('history.undo', {}));
    await q.settle();
    expect(q.models.sequence.structure.value).toBe(ref);
    expect(factsOf(viewerOf(q)).units).toHaveLength(5);
    await ok(q.commands.run('history.redo', {}));
    await q.settle();
    expect(q.models.sequence.structure.value).toBeUndefined();
  });

  it('a linked SeqViewSpec’s structure removed: no structure, its complex unlinked', async () => {
    const q = await make();
    const ref = await load1tup(q);
    await ok(q.commands.run('data.load-svs', { data: svsOf1tup() }));
    await q.settle();
    expect(q.models.sequence.structure.value).toBe(ref);
    await ok(q.commands.run('structure.remove', { structure: ref }));
    await q.settle();
    expect(q.models.sequence.structure.value).toBeUndefined();
    expect(q.models.sequence.unlinked.value).toEqual(['1TUP']);
  });

  it('an unlinked SeqViewSpec matches again on a scene change, never on a trajectory frame', async () => {
    const q = await make({ trajectory: true });
    await ok(q.commands.run('data.load-svs', { data: svsOf1tup() }));
    const r = await ok<LoadResult>(
      q.commands.run('data.load-trajectory', {
        model: { file: file('trajectory/protein.pdb') },
        coordinates: { file: file('trajectory/protein.dcd') },
      }),
    );
    await q.settle();
    const matched = RuntimeCounts.matched;
    for (const frame of [1, 2, 3]) {
      await ok(q.commands.run('trajectory.set-frame', { structure: r.structures[0], frame }));
      await q.settle();
    }
    expect(RuntimeCounts.matched).toBe(matched);
    expect(q.models.sequence.unlinked.value).toEqual(['1TUP']);
  });

  it('select a residue in the band, clear it in 3D, select it in 3D: the band lights it (no stale echo filter)', async () => {
    const q = await make();
    const ref = await load1tup(q);
    const v = viewerOf(q);
    const [a] = proteins(v);
    const at = a.observed[0] + 10;
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    const band = location({ parts: [{ system: a.address, ranges: [at, at + 1] }] });
    v.selection.set({ ...v.selection.value.value, location: band, shown: band });
    vi.advanceTimersByTime(20);
    vi.useRealTimers();
    await q.settle();
    expect(q.models.selection.lociOf(ref)).toBeDefined();
    await ok(q.commands.run('selection.clear', {}));
    await q.settle();
    expect(v.selection.value.value.shown.parts).toEqual([]);
    const address = `${a.chain}:${at + 1}`;
    await ok(q.commands.run('selection.set', { target: { select: { address, numbering: 'label' } } }));
    await q.settle();
    expect(v.selection.value.value.shown.parts.map((p) => [p.system, [...p.ranges]])).toEqual([
      [a.address, [at, at + 1]],
    ]);
  });

  it('config.sequence.syncLimits defaults are Seq*’s', () => {
    const { hover, select, residues } = DefaultStructPluginConfig().sequence.syncLimits;
    expect({ hover, select }).toEqual(DefaultSyncLimits);
    expect(residues).toBe(50_000);
  });
});

/** A SeqViewSpec naming 1TUP's chains A and B over two sequences of their length. */
function svsOf1tup(name = '1TUP', range?: [number, number], ruler?: string) {
  const b = createSeqSpec({ title: 'p53 core' });
  const p53 = b.data.sequence('p53', { alphabet: 'protein', letters: 'X'.repeat(300) }, (s) => {
    if (ruler) s.numbering(ruler, { method: 'offset', by: 1000 });
  });
  const complex = b.data.complex('tup', { name }, (c) => {
    c.unit('A', { of: p53, chain: 'A', ...(range ? { range } : {}) });
    c.unit('B', { of: p53, chain: 'B' });
  });
  b.views.view('main', (v) =>
    v.section('c', { of: complex }, (s) => {
      if (ruler) s.track('n').layer('n', { type: 'ruler', numbering: ruler });
      return s.track('l').layer('l', { type: 'letters' });
    }),
  );
  return printJson(b.build());
}

describe('data.load-svs', () => {
  it('a SeqViewSpec loads, one step, and links to the loaded structure its complex names', async () => {
    const q = await make();
    const ref = await load1tup(q);
    // named by the extended form of its id: the same entry
    const r = await q.commands.run('data.load-svs', { data: svsOf1tup('pdb_00001tup') });
    expect(r.ok).toBe(true);
    await q.settle();
    expect(q.models.sequence.source.value).toBe('svs');
    expect(q.models.sequence.structure.value).toBe(ref);
    expect(q.models.sequence.unlinked.value).toEqual([]);
    // undone: the band shows 1TUP's description again
    await ok(q.commands.run('history.undo', {}));
    expect(q.models.sequence.source.value).toBe('structure');
  });

  it('a SeqViewSpec with a ruler of its own: the lens and a helix’s range as its ruler counts, whatever is set', async () => {
    const q = await make();
    await load1tup(q);
    await ok(q.commands.run('data.load-svs', { data: svsOf1tup('1TUP', undefined, 'mine') }));
    await q.settle();
    const s = q.models.sequence;
    const system = s.current!.view.resolved.value!.sections[0].blocks![0].axis.system;
    const item = { key: 0, label: '0', start: 8, end: 13, kind: 'helix' };
    const says = () =>
      s.cells!.secondary({ track: 'secondary', type: 'secondary', system, position: 9, number: '', item });
    const r = await q.commands.run('sequence.set-numbering', { numbering: 'auth' });
    expect(r.message).toBe(
      "The loaded SeqViewSpec’s rulers count as it says; a structure’s sequence shows the author's numbers",
    );
    expect(says()).toEqual({ text: 'Helix', note: '1008–1012' });
    // where the lens is: Seq*'s own words, by that ruler
    expect(s.where!({ system, start: 8, end: 13 })).toBeUndefined();
  });

  it('a SeqViewSpec matching nothing loaded loads anyway, says so, and links when the structure arrives (EC-59)', async () => {
    const q = await make();
    const r = await q.commands.run('data.load-svs', { data: svsOf1tup() });
    expect(r.ok).toBe(true);
    await q.settle();
    expect(q.models.sequence.unlinked.value).toEqual(['1TUP']);
    expect((q as StructPluginInternals).log.entries.value.some((e) => e.code === 'struct.sequence.unlinked')).toBe(
      true,
    );
    const ref = await load1tup(q);
    expect(q.models.sequence.unlinked.value).toEqual([]);
    expect(q.models.sequence.structure.value).toBe(ref);
  });

  it('a `.seqx` archive opens the structures it carries as files, in the same step, and links them', async () => {
    const q = await make();
    const index = { archive: 'seqx', version: 1, spec: 'spec.json', files: ['1tup.bcif'] };
    const enc = new TextEncoder();
    const bytes = new Uint8Array(
      await zip(SyncRuntimeContext, {
        'index.json': enc.encode(JSON.stringify(index)),
        'spec.json': enc.encode(svsOf1tup()),
        '1tup.bcif': bytesOf('1tup.bcif'),
      }),
    );
    const r = await ok<LoadResult>(q.commands.run('data.load-files', { files: [{ name: 'p53.seqx', bytes }] }));
    await q.settle();
    expect(r.structures).toHaveLength(1);
    expect(q.models.sequence.source.value).toBe('svs');
    expect(q.models.sequence.structure.value).toBe(r.structures[0]);
    // one step: one undo leaves nothing
    await ok(q.commands.run('history.undo', {}));
    expect(q.models.scene.resolveStructures().refs).toEqual([]);
  });

  it('a `.seqx` that is no zip (garbage) fails `struct.svs.invalid`', async () => {
    const q = await make();
    const g = await q.commands.run('data.load-files', {
      files: [{ name: 'g.seqx', bytes: new TextEncoder().encode('garbage') }],
    });
    expect(g.ok).toBe(false);
    expect((g as { detail?: { code?: string } }).detail?.code).toBe('struct.svs.invalid');
  });

  it('the spec’s own issues are the load’s issues (`struct.svs.issue`), and it still loads', async () => {
    const q = await make();
    await load1tup(q);
    const r = await q.commands.run('data.load-svs', { data: svsOf1tup('1TUP', [10, 9999]) });
    expect(r.ok).toBe(true);
    const issues = (r.value as LoadResult).issues;
    expect(issues.length).toBeGreaterThan(0);
    expect(issues[0].code).toBe('struct.svs.issue');
    expect(issues[0].message).toMatch(/^seq\./);
  });

  it('what is not a SeqViewSpec fails `struct.svs.invalid`; exactly one source (`struct.data.source`)', async () => {
    const q = await make();
    const bad = await q.commands.run('data.load-svs', { data: '{"kind":"root"}' });
    expect(bad.ok).toBe(false);
    expect((bad as { detail?: { code?: string } }).detail?.code).toBe('struct.svs.invalid');
    const two = await q.commands.run('data.load-svs', { data: 'x', url: 'y' } as never);
    expect((two as { detail?: { code?: string } }).detail?.code).toBe('struct.data.source');
  });
});

describe("a load's structure to come (plugin › Sequence, The band's structure)", () => {
  const LigandOnly = `data_x
_entity.id 1
_entity.type non-polymer
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
HETATM 1 C C1 BEN A 1 . 0 0 0
HETATM 2 C C2 BEN A 1 . 1.4 0 0
`;
  const watch = async () => {
    const q = await make();
    const { sequence, loads } = q.models;
    const told: string[] = [];
    const tell = () => {
      const state = loads.state.value.at(-1)?.state ?? 'landed';
      told.push(`${state}: ${sequence.coming.value ? 'coming' : sequence.structure.value ? 'shown' : 'none'}`);
    };
    sequence.coming.listen(tell);
    sequence.structure.listen(tell);
    return { q, told };
  };

  it('is told while it is built, and until the band shows it', async () => {
    const { q, told } = await watch();
    await load1tup(q);
    expect(told).toEqual(['building: coming', 'landed: shown', 'landed: shown']);
  });

  it('is none for a structure with no polymer and for a load that nobody follows', async () => {
    const { q, told } = await watch();
    await ok(q.commands.run('data.load-data', { data: LigandOnly, format: 'mmcif' } as never));
    await q.settle();
    await ok(q.commands.run('sequence.follow', { on: false }));
    await load1tup(q);
    expect(told.filter((t) => t.endsWith('coming'))).toEqual([]);
  });
});

describe('track names (plugin › Sequence, Track names)', () => {
  it('no column of them beside the band, unless it is asked for', async () => {
    const width = async (sequence?: object) => {
      await p?.dispose();
      const features = [Selection, Focus, Hover, Sequence];
      p = (await testStructPlugin({ features, config: { sequence } } as never)) as StructPluginInternals;
      await load1tup(p);
      await p.settle();
      return p.models.sequence.current!.context.renderConfig.labelWidth;
    };
    expect(await width()).toBe(0);
    expect(await width({ trackNames: true })).toBeGreaterThan(0);
  });
});

describe('on demand (plugin › Sequence, On demand)', () => {
  const waiting = async () => {
    await p?.dispose();
    p = (await testStructPlugin({
      features: [Selection, Focus, Hover, Sequence],
      config: { sequence: { onDemand: true } },
    } as never)) as StructPluginInternals;
    return p;
  };

  it('makes nothing until it is wanted; shows then what it would have, and follows', async () => {
    const q = await waiting();
    const { sequence } = q.models;
    const one = await load1tup(q);
    await q.settle();
    expect([sequence.current, sequence.asked.value, sequence.coming.value]).toEqual([undefined, undefined, undefined]);
    await sequence.want();
    expect(sequence.structure.value).toBe(one);
    await ok(q.commands.run('sequence.show', { structure: null }));
    await sequence.want();
    expect(sequence.structure.value).toBeUndefined();
  });

  it('a command that shows one makes it wanted; what was not followed is not shown', async () => {
    const q = await waiting();
    const { sequence } = q.models;
    const one = await load1tup(q);
    await ok(q.commands.run('sequence.show', { structure: one }));
    expect(sequence.structure.value).toBe(one);
    const other = await waiting();
    await ok(other.commands.run('sequence.follow', { on: false }));
    await load1tup(other);
    await other.models.sequence.want();
    expect(other.models.sequence.structure.value).toBeUndefined();
  });
});
