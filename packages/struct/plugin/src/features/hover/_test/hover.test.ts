/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { MarkerAction } from '@molstar/core/util/marker-action';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { checkConformance } from '../../../commands/conformance.js';
import { manualClock } from '../../../engine/ports.js';
import type { HoverEvent } from '../../../events/types.js';
import type { HoverState } from '../../../models/hover.js';
import { escapeHtml, type LabelProvider, LabelRegistry, lineText } from '../../../models/hover-labels.js';
import type { StructTargetReader } from '../../../selection/reader.js';
import type { StructFeature } from '../../../spec.js';
import { CoreLabels } from '../labels.js';
import { atomLoci, hover, hoverEvents, Leave, type PointerTestPlugin, pointerTestPlugin } from './pointer-fixture.js';

// The hover (plugin › Interaction): one hover per surface, written in place, its target and lines made when read; the
// label-line registry; the highlight channels and marks, written to the engine's one highlight once a frame.
let calls = 0;
const Counting: LabelProvider = {
  id: 'ext:test.counting',
  priority: -10,
  line: () => {
    calls++;
    return { text: 'counted', tone: 'muted' };
  },
};
/** A provider that takes `stepMs` of the clock port's time (none: it adds no line). */
let stepMs = 0;
const clock = manualClock({ now: 'frame' });
const Stepping: LabelProvider = {
  id: 'ext:test.stepping',
  priority: -20,
  line: () => {
    if (!stepMs) return undefined;
    clock.step(stepMs);
    return { text: 'stepped' };
  },
};
const Extension: StructFeature = { id: 'label-test', title: 'Label test', labels: [Counting, Stepping] };

let p: PointerTestPlugin;
beforeAll(async () => {
  // the label budget is timed on the clock port: a manual clock's frame time, so a loaded machine drops no line
  p = await pointerTestPlugin({ features: [Extension], clock });
});
afterAll(() => p.dispose());
afterEach(async () => {
  hover(p.engine, Leave);
  await p.run('hover.clear');
  await p.run('highlight.clear');
  for (const owner of p.models.highlight.marks.value.keys()) await p.run('highlight.unmark', { owner });
  await p.settle();
  calls = 0;
});

const current = () => p.models.hover.current.value;
const reader = () => p.plugin.targets as StructTargetReader;

describe('models.hover', () => {
  it('is one object written in place; a move within the residue changes nothing, a leave clears it', () => {
    const told: (HoverState | undefined)[] = [];
    const off = p.models.hover.current.listen((v) => told.push(v));
    const [a, b] = hoverEvents(p.structure, 2, 40);
    hover(p.engine, a);
    const first = current();
    expect(first).toBeDefined();
    // the next atom of the same residue: the same target at the hover level
    hover(p.engine, { ...a, current: { loci: atomLoci(p.structure, 1) } });
    hover(p.engine, { ...a, current: { loci: atomLoci(p.structure, 0) } });
    expect(told).toHaveLength(1);
    hover(p.engine, b);
    expect(told).toHaveLength(2);
    expect(current()).toBe(first);
    hover(p.engine, Leave);
    expect(current()).toBeUndefined();
    expect(p.models.hover.on('canvas', 'main').value).toBeUndefined();
    off();
  });

  it('its target and label are made when read, once per hover', () => {
    for (const e of hoverEvents(p.structure, 5, 40)) hover(p.engine, e);
    expect(calls).toBe(0);
    const h = current()!;
    expect(h.target?.structures).toEqual([p.structureRef]);
    expect(p.plugin.targets.resolve(h.target!).count.residues).toBe(1);
    const label = h.label;
    expect(calls).toBe(1);
    expect(h.label).toBe(label);
    expect(h.lines.length).toBeGreaterThan(2);
    expect(calls).toBe(1);
    hover(p.engine, hoverEvents(p.structure, 7, 40)[6]);
    expect(h.label).not.toBe(label);
    expect(calls).toBe(2);
  });

  it('a hover event goes out per change, the state already written; its target and label read from it', () => {
    const seen: HoverEvent[] = [];
    const off = p.plugin.on('hover', (e) => {
      expect(current()?.surface).toBe(e.target ? 'canvas' : undefined);
      seen.push(e);
    });
    const [a, b] = hoverEvents(p.structure, 2, 40);
    hover(p.engine, a);
    hover(p.engine, a);
    hover(p.engine, b);
    hover(p.engine, Leave);
    off();
    expect(seen.map((e) => [e.surface, !!e.target])).toEqual([
      ['canvas', true],
      ['canvas', true],
      ['canvas', false],
    ]);
    expect(seen[0].label).toContain('Chain A');
    expect(seen[0].loci()?.elements.length).toBe(1);
    expect(JSON.parse(JSON.stringify(seen[0].target))).toMatchObject({ structures: [p.structureRef] });
  });

  it('a surface’s hover (`hover.set`) is its own, and the current one; `hover.clear` leaves', async () => {
    const target = { structures: [p.structureRef], select: { address: 'A:10' } };
    await p.run('hover.set', { target, surface: 'sequence' });
    expect(p.models.hover.on('sequence').value?.target).toEqual(target);
    expect(current()?.surface).toBe('sequence');
    expect(current()?.label).toContain('Chain A');
    expect((await p.run('hover.set', { target, surface: 'sequence' })).changed).toBe(false);
    await p.run('hover.set', { target: 'A:11', surface: 'sequence' });
    expect(p.models.hover.on('sequence').value?.target?.select).toMatchObject({ address: 'A:11' });
    await p.run('hover.clear', { surface: 'sequence' });
    expect(current()).toBeUndefined();
  });
});

describe('label lines', () => {
  it('the core’s lines: the residue in the person’s numbering, the chain with its entity, the structure muted', async () => {
    await p.run('hover.set', { target: 'A:10' });
    const lines = current()!.lines;
    expect(lines.map((l) => l.format)).toEqual(['html', 'html', 'html', undefined]);
    expect(lines[0].text).toMatch(/^<b>[A-Z]{3} 10<\/b>/);
    expect(lines[1].text).toMatch(/^Chain <b>A<\/b>/);
    expect(lines[2]).toMatchObject({ tone: 'muted' });
    expect(lines[3]).toEqual({ text: 'counted', tone: 'muted' });
    expect(current()!.label.split('\n')[0]).toMatch(/^[A-Z]{3} 10/);
    await p.run('hover.set', { target: 'A:10.CA' });
    expect(current()!.lines[0].text).toBe('<b>CA</b> <small>C</small>');
  });

  it("the providers' budget is the clock port's time: past it on the clock three times, a provider is off", async () => {
    stepMs = 5;
    try {
      for (const address of ['A:10', 'A:11', 'A:12']) {
        await p.run('hover.set', { target: address });
        // (made, so shown)
        expect(current()!.lines.map((l) => l.text)).toContain('stepped');
      }
      await p.run('hover.set', { target: 'A:13' });
      expect(current()!.lines.map((l) => l.text)).not.toContain('stepped');
      expect(p.plugin.issues.value.some((i) => i.code === 'struct.label.slow')).toBe(true);
    } finally {
      stepMs = 0;
    }
  });

  it('the pointer fixture’s own clock is frame time: a provider slow in real time (a loaded machine) keeps its line', async () => {
    // what canvas-marks' bond label read once in a full run: its line skipped past the 2 ms budget on real time
    const Busy: LabelProvider = {
      id: 'ext:test.busy',
      priority: -30,
      line: () => {
        const t = performance.now();
        while (performance.now() - t < 5) {}
        return { text: 'busy' };
      },
    };
    const q = await pointerTestPlugin({ features: [{ id: 'busy-test', title: 'Busy', labels: [Busy] }] });
    try {
      for (const address of ['A:10', 'A:11', 'A:12']) {
        await q.run('hover.set', { target: address });
        expect(q.models.hover.current.value!.lines.map((l) => l.text)).toContain('busy');
      }
      expect(q.plugin.issues.value.some((i) => i.code === 'struct.label.slow')).toBe(false);
    } finally {
      await q.dispose();
    }
  });

  it('`html` lines use only inline tags, and the data in them is escaped', async () => {
    // what a view of a line may allow: inline marks, nothing that loads or runs
    const allowed = new Set(['b', 'strong', 'i', 'em', 'sub', 'sup', 'small', 'br']);
    for (const address of ['A:10', 'A:10.CA', 'A:1-20', 'A']) {
      await p.run('hover.set', { target: address });
      for (const line of current()!.lines.filter((l) => l.format === 'html'))
        for (const m of line.text.matchAll(/<\/?([a-zA-Z]+)[^>]*>/g))
          expect(allowed.has(m[1].toLowerCase())).toBe(true);
    }
    expect(escapeHtml(`<script>"x" & 'y'</script>`)).toBe(
      '&lt;script&gt;&quot;x&quot; &amp; &#39;y&#39;&lt;/script&gt;',
    );
    expect(lineText({ text: '<b>A &amp; B</b><br>C', format: 'html' })).toBe('A & B C');
  });

  it('a format the host left out is shown as its text; a group’s lines merge', () => {
    const t = {
      target: { select: { all: true } },
      key: '',
      byStructure: new Map(),
      count: { atoms: 1, residues: 1, chains: 1 },
      rule: 'named',
    } as const;
    const ctx = { numbering: 'auth', surface: 'canvas', loci: () => undefined } as const;
    const providers: LabelProvider[] = [
      { id: 'a', priority: 3, line: () => ({ text: '<b>A</b>', format: 'html' }) },
      { id: 'v1', priority: 2, group: 'Validation', line: () => ({ text: 'clash', tone: 'warning' }) },
      { id: 'v2', priority: 1, group: 'Validation', line: () => ({ text: 'outlier' }) },
    ];
    const r = new LabelRegistry(providers, { ...p.plugin.config.interaction.labels, formats: ['text'] }, () => {});
    expect(r.lines(t, ctx)).toEqual([
      { text: 'A', format: 'text' },
      { text: 'Validation: clash; outlier', tone: 'warning' },
    ]);
    const priority = new LabelRegistry(
      providers,
      { ...p.plugin.config.interaction.labels, priority: { v2: 9 } },
      () => {},
    );
    expect(priority.providers.map((x) => x.id)).toEqual(['v2', 'a', 'v1']);
  });

  it('a provider past its budget three times in a row is off, said once, the core’s never; a throw is said', () => {
    let now = 0;
    const issues: string[] = [];
    const slow: LabelProvider = {
      id: 'slow',
      line: () => {
        now += 5;
        return { text: 'slow' };
      },
    };
    const broken: LabelProvider = {
      id: 'broken',
      line: () => {
        throw new Error('nope');
      },
    };
    const r = new LabelRegistry(
      [slow, { ...slow, id: 'core.late', core: true }, broken, { id: 'ok', line: () => ({ text: 'ok' }) }],
      p.plugin.config.interaction.labels,
      (i) => issues.push(i.code),
      () => now,
    );
    const t = {
      target: { select: { all: true } },
      key: '',
      byStructure: new Map(),
      count: { atoms: 1, residues: 1, chains: 1 },
      rule: 'named',
    } as const;
    const ctx = { numbering: 'auth', surface: 'canvas', loci: () => undefined } as const;
    // (a line that was made is shown: a click on a busy machine names its residue)
    for (let i = 0; i < 3; i++) expect(r.lines(t, ctx).map((l) => l.text)).toEqual(['slow', 'slow', 'ok']);
    expect(r.lines(t, ctx).map((l) => l.text)).toEqual(['slow', 'ok']);
    expect([...r.off]).toEqual(['slow']);
    expect(issues).toEqual(['struct.label.threw', 'struct.label.slow']);
    expect(issues).toContain('struct.label.slow');
    expect(issues.filter((c) => c === 'struct.label.threw')).toHaveLength(1);
  });

  itWithin('the core’s providers take under 0.1 ms for a residue', async (within) => {
    await p.run('hover.set', { target: 'A:10' });
    const h = current()!;
    const resolved = p.plugin.targets.resolve(h.target!);
    const loci = reader().resolveLoci(h.target!).loci.get(p.structureRef);
    const ctx = { numbering: 'auth', surface: 'canvas', loci: () => loci } as const;
    for (const provider of CoreLabels) {
      for (let i = 0; i < 100; i++) provider.line(resolved, ctx);
      const n = 1000;
      const t0 = performance.now();
      within(0.1 * n, () => {
        for (let i = 0; i < n; i++) provider.line(resolved, ctx);
      });
      if (isBounded(within))
        process.stdout.write(
          `label provider ${provider.id}: ${((performance.now() - t0) / n).toFixed(4)} ms a residue\n`,
        );
    }
  });
});

describe('highlight channels and marks', () => {
  const lociHighlights = () => p.engine.managers.interactivity.lociHighlights;

  it('a channel is written only when its target changes; `hover` is the hover model’s, read live', async () => {
    const told = vi.fn();
    const off = p.models.highlight.channels.listen(told);
    const target = { structures: [p.structureRef], select: { address: 'A:20' } };
    expect((await p.run('highlight.set', { channel: 'search', target })).changed).toBe(true);
    expect((await p.run('highlight.set', { channel: 'search', target })).changed).toBe(false);
    expect(told).toHaveBeenCalledTimes(1);
    hover(p.engine, hoverEvents(p.structure, 1)[0]);
    expect(told).toHaveBeenCalledTimes(2);
    const map = p.models.highlight.channels.value;
    expect([...map.keys()]).toEqual(['hover', 'search']);
    expect(map.get('hover')?.structures).toEqual([p.structureRef]);
    await p.run('highlight.clear', { channel: 'search' });
    expect(map.has('search')).toBe(false);
    off();
  });

  it('marks by owner, two tones; unmark one or all', async () => {
    const a = { structures: [p.structureRef], select: { address: 'A:1-10' } };
    const b = { structures: [p.structureRef], select: { address: 'A:30-40' } };
    await p.run('highlight.mark', { owner: 'pae', target: a });
    await p.run('highlight.mark', { owner: 'pae', target: b, tone: 'secondary', dim: true });
    expect(p.models.highlight.marks.value.get('pae')).toEqual([
      { target: a, tone: 'primary', dim: false },
      { target: b, tone: 'secondary', dim: true },
    ]);
    await p.run('highlight.unmark', { owner: 'pae', target: a });
    expect(p.models.highlight.marks.value.get('pae')).toHaveLength(1);
    await p.run('highlight.unmark', { owner: 'pae' });
    expect(p.models.highlight.marks.value.has('pae')).toBe(false);
  });

  it('a repeated mark changes nothing, an empty name being none', async () => {
    const a = { structures: [p.structureRef], select: { address: 'A:1-10' } };
    const m = p.models.highlight as unknown as { version: number };
    expect((await p.run('highlight.mark', { owner: 'pae', target: a })).changed).toBe(true);
    const v = m.version;
    expect((await p.run('highlight.mark', { owner: 'pae', target: a, name: '' })).changed).toBe(false);
    expect(m.version).toBe(v);
    await p.run('highlight.unmark', { owner: 'pae' });
  });

  it("a mark's tones in 3D: bits of their own, drawn while their owner has them, a hover over and off them; cleared with the owner", async () => {
    const h = lociHighlights();
    const actions: { action: MarkerAction; residues: number }[] = [];
    const provider = (l: { loci: unknown }, action: MarkerAction) =>
      actions.push({ action, residues: StructureElement.Loci.size(l.loci as StructureElement.Loci) });
    h.addProvider(provider as never);
    const isMark = (a: MarkerAction) =>
      a === MarkerAction.MarkPrimary ||
      a === MarkerAction.MarkSecondary ||
      a === MarkerAction.UnmarkPrimary ||
      a === MarkerAction.UnmarkSecondary;
    try {
      const a = { structures: [p.structureRef], select: { address: 'A:1-3' } };
      const b = { structures: [p.structureRef], select: { address: 'A:30-31' } };
      await p.run('highlight.mark', { owner: 'pae', target: a, tone: 'primary' });
      await p.settle();
      expect(actions.map((x) => x.action)).toEqual([MarkerAction.MarkPrimary]);
      actions.length = 0;
      await p.run('highlight.mark', { owner: 'pae', target: b, tone: 'secondary' });
      await p.settle();
      // the marks written again: cleared first, then each in its tone
      const marked = actions.filter((x) => x.action !== MarkerAction.UnmarkPrimary);
      expect(marked.map((x) => x.action)).toEqual([MarkerAction.MarkPrimary, MarkerAction.MarkSecondary]);
      expect(marked[1].residues).toBe(
        StructureElement.Loci.size(reader().resolveLoci('A:30-31').loci.get(p.structureRef)!),
      );
      // a hover over them (the plot's crosshair) and off: the highlight comes and goes, the marks stay
      actions.length = 0;
      await p.run('hover.set', {
        target: { structures: [p.structureRef], select: { address: 'A:2' } },
        surface: 'pae',
      });
      await p.settle();
      expect(actions.map((x) => x.action)).toContain(MarkerAction.Highlight);
      await p.run('hover.clear', { surface: 'pae' });
      await p.settle();
      expect(actions.map((x) => x.action)).toContain(MarkerAction.RemoveHighlight);
      expect(actions.filter((x) => isMark(x.action))).toEqual([]);
      actions.length = 0;
      await p.run('highlight.unmark', { owner: 'pae' });
      await p.settle();
      expect(actions.map((x) => x.action).sort()).toEqual(
        [MarkerAction.UnmarkPrimary, MarkerAction.UnmarkSecondary].sort(),
      );
    } finally {
      h.removeProvider(provider as never);
    }
  });

  it('marks that resolve to nothing still clear the old tones and render (no stale tone)', async () => {
    const h = lociHighlights();
    const actions: { action: MarkerAction; noRender: boolean }[] = [];
    const provider = (_: unknown, action: MarkerAction, noRender = false) => actions.push({ action, noRender });
    h.addProvider(provider as never);
    try {
      await p.run('highlight.mark', {
        owner: 'pae',
        target: { structures: [p.structureRef], select: { address: 'A:1-3' } },
      });
      await p.settle();
      actions.length = 0;
      // the box moved where nothing resolves (still a mark of its owner's): the old tone goes, and the frame is drawn
      await p.run('highlight.mark', {
        owner: 'pae',
        target: { structures: [p.structureRef], select: { address: 'Z:1-3' } },
      });
      await p.settle();
      expect(actions).toEqual([{ action: MarkerAction.UnmarkPrimary, noRender: false }]);
    } finally {
      h.removeProvider(provider as never);
    }
  });

  it('the 3D highlight is the top channel’s, written once a frame however many changes came', async () => {
    const h = lociHighlights();
    const write = vi.spyOn(h, 'highlight');
    const events = hoverEvents(p.structure, 20, 30);
    for (const e of events) hover(p.engine, e);
    expect(write).not.toHaveBeenCalled();
    await p.settle();
    // twenty hovers, one write: the last hover's residue
    expect(write).toHaveBeenCalledTimes(1);
    expect(p.plugin.targets.resolve(p.models.highlight.channels.value.get('hover')!).count.residues).toBe(1);
    // a lower channel under the hover: nothing to write
    await p.run('highlight.set', { channel: 'search', target: 'A:100' });
    expect(write).toHaveBeenCalledTimes(1);
    hover(p.engine, Leave);
    await p.settle();
    expect(write).toHaveBeenCalledTimes(2);
    // the hover left: the search channel's atoms
    const drawn = write.mock.calls[1][0].loci as StructureElement.Loci;
    const search = reader().resolveLoci('A:100').loci.get(p.structureRef)!;
    expect(StructureElement.Loci.areEqual(drawn, search)).toBe(true);
    write.mockRestore();
  });

  it('every hover and highlight command conforms: params, results, transient (never a step)', async () => {
    const own = (id: string) => /^(hover|highlight)\./.test(id);
    const target = 'A:5';
    const cases: Record<string, object> = {
      'hover.set': { target, surface: 'sequence' },
      'hover.clear': {},
      'hover.shift': { on: true },
      'highlight.set': { channel: 'search', target },
      'highlight.clear': {},
      'highlight.mark': { owner: 'pae', target },
      'highlight.unmark': { owner: 'pae' },
    };
    const skip = Object.fromEntries(
      p.plugin.commands.commands.value.filter((c) => !own(c.id)).map((c) => [c.id, 'not the hover feature’s']),
    );
    expect(await checkConformance(p.plugin, { cases, skip })).toEqual([]);
    expect(
      p.plugin.commands.commands.value
        .map((c) => c.id)
        .filter(own)
        .sort(),
    ).toEqual(Object.keys(cases).sort());
  });
});
