/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Tool mode (plugin › Tools › Tool mode): `tool.set` gives the canvas's clicks to a tool, Escape and another tool
// release them, and the pointer bindings act again. The measure tool over 1CBS, clicked as the canvas clicks.

import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import type { StructCommand } from '../../../commands/types.js';
import type { StructFeature } from '../../../spec.js';
import { fakeFont } from '../../../selection/_test/font.js';
import { atomLoci, click, type PointerTestPlugin, pointerTestPlugin } from '../../hover/_test/pointer-fixture.js';
import type { StructTool } from '../../tools/tool.js';
import { Measurement } from '../index.js';
import { Tools } from '../../tools/index.js';

// A host's tool beside the measure tool: its picks are its own command's; a pick of a residue 1 throws.
const picked: unknown[] = [];
const mark: StructCommand<{ target: unknown }> = {
  id: 'host.mark',
  title: 'Mark',
  category: 'Host',
  effect: 'view',
  params: () => ({ target: PD.Value<unknown>(undefined) }),
  async run({ target }) {
    if ((target as { fail?: boolean }).fail) throw new Error('The mark broke');
    picked.push(target);
    return { changed: true, message: 'Marked' };
  },
};
const ended: string[] = [];
const end: StructCommand<object> = {
  id: 'host.end-mark',
  title: 'End marking',
  category: 'Host',
  effect: 'view',
  async run() {
    ended.push('ended');
    return { changed: true };
  },
};
const Marker: StructTool = {
  id: 'host-marker',
  title: 'Marker',
  hint: () => 'Click to mark',
  pick: (target) => ({ command: 'host.mark', args: { target } }),
  end: () => ({ command: 'host.end-mark' }),
};
const HostTools: StructFeature = {
  id: 'host-tools',
  title: 'Host tools',
  commands: () => [mark, end],
  tools: [Marker],
};

let p: PointerTestPlugin;
beforeAll(async () => {
  fakeFont();
  p = await pointerTestPlugin({ features: [Tools, Measurement, HostTools] });
});
afterAll(async () => {
  await p.dispose();
  setCanvasModule(undefined);
  clearFontAtlasCache();
});
afterEach(async () => {
  picked.length = 0;
  await p.run('tool.clear');
  for (const m of (await p.run<readonly { ref: string }[]>('measurement.list')).data ?? [])
    await p.run('measurement.remove', { ref: m.ref });
  await p.run('selection.set-mode', { mode: 'interact' });
  await p.run('selection.clear').catch(() => undefined);
  await p.run('focus.clear').catch(() => undefined);
  await p.settle();
});

const none = { shift: false, alt: false, control: false, meta: false };
const kinds = async () =>
  ((await p.run<readonly { kind: string }[]>('measurement.list')).data ?? []).map((m) => m.kind).sort();
// each atom a residue or more apart, so no two clicks are one target
let next = 0;
const clickAtom = async (modifiers = {}) => {
  click(p.engine, atomLoci(p.structure, (next += 17)), modifiers);
  await p.settle();
};

describe('tool mode', () => {
  it('a click picks while the tool is on, at the measure level; the selection and the focus stay', async () => {
    await p.run('selection.set-mode', { mode: 'select' });
    const r = await p.run('tool.set', { tool: 'measure', args: { kind: 'distance' } });
    expect(r.message).toBe('Measure: Click two atoms for a distance');
    expect(p.models.tool.value).toMatchObject({ id: 'measure', granularity: 'measure', hint: expect.any(String) });
    expect(p.models.measureTool.value).toMatchObject({ kind: 'distance', picks: [] });
    const steps = p.models.history.steps.value.length;
    expect(p.models.tool.value?.status?.value).toBeUndefined();
    await clickAtom();
    expect(p.models.measureTool.value?.picks).toHaveLength(1);
    // the picks so far, live on the active tool's chip
    expect(p.models.tool.value?.status?.value).toBe('1 of 2 picked');
    // one atom, not the residue the select level would make
    expect(p.models.measureTool.value?.picks[0]).toMatchObject({ select: { bundle: expect.anything() } });
    // a modifier is a pick too: a tool's clicks never change the selection (EC-345)
    await clickAtom({ shift: true });
    expect(await kinds()).toEqual(['distance']);
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    expect(p.models.selection.summary.value.count.atoms).toBe(0);
    expect(p.models.focus.current.value).toBeUndefined();
    // still on: the next click starts the next distance
    expect(p.models.tool.value?.id).toBe('measure');
    await clickAtom();
    expect(p.models.measureTool.value?.picks).toHaveLength(1);
  });

  it('two quick clicks are two picks, never a double click (no focus)', async () => {
    await p.run('tool.set', { tool: 'measure', args: { kind: 'angle' } });
    const at = (next += 17);
    click(p.engine, atomLoci(p.structure, at));
    click(p.engine, atomLoci(p.structure, at + 9));
    await p.settle();
    expect(p.models.measureTool.value).toMatchObject({ kind: 'angle', picks: [expect.anything(), expect.anything()] });
    expect(p.models.focus.current.value).toBeUndefined();
  });

  it('another kind starts again with the tool on throughout, the picks dropped', async () => {
    await p.run('tool.set', { tool: 'measure', args: { kind: 'distance' } });
    await clickAtom();
    expect(p.models.measureTool.value?.picks).toHaveLength(1);
    const seen: unknown[] = [];
    const sub = p.models.tool.subscribe((t) => seen.push(t?.args.kind));
    await p.run('tool.set', { tool: 'measure', args: { kind: 'angle' } });
    sub.unsubscribe();
    expect(seen).not.toContain(undefined);
    expect(seen.at(-1)).toBe('angle');
    expect(p.models.measureTool.value).toMatchObject({ kind: 'angle', picks: [] });
  });

  it('another kind stopped before it starts leaves no tool on and no picks', async () => {
    await p.run('tool.set', { tool: 'measure', args: { kind: 'distance' } });
    await clickAtom();
    expect(p.models.measureTool.value?.picks).toHaveLength(1);
    const stop = new AbortController();
    const sub = p.models.tool.subscribe((t) => {
      if (t?.args.kind === 'angle') stop.abort();
    });
    const r = await p.plugin.commands.run(
      'tool.set',
      { tool: 'measure', args: { kind: 'angle' } },
      { signal: stop.signal },
    );
    sub.unsubscribe();
    await p.settle();
    expect(r.ok).toBe(false);
    expect(p.models.tool.value).toBeUndefined();
    expect(p.models.measureTool.value).toBeUndefined();
  });

  it('Escape releases the canvas: the picks dropped, the bindings act again', async () => {
    await p.run('tool.set', { tool: 'measure' });
    await clickAtom();
    expect(p.plugin.input.keyInput('escape', none, 'canvas')).toBe('tool.escape');
    await p.settle();
    expect(p.models.tool.value).toBeUndefined();
    expect(p.models.measureTool.value).toBeUndefined();
    // Interact: a plain click focuses again
    await clickAtom();
    expect(p.models.focus.current.value).toBeDefined();
    // with no tool, Escape goes on (the viewer's ladder)
    expect(p.plugin.input.keyInput('escape', none, 'canvas')).toBeUndefined();
  });

  it('another tool releases it: the measure tool ends, the host tool takes the clicks', async () => {
    await p.run('tool.set', { tool: 'measure' });
    await clickAtom();
    const r = await p.run('tool.set', { tool: 'host-marker' });
    expect(r.message).toBe('Marker: Click to mark (Measure ended)');
    expect(p.models.measureTool.value).toBeUndefined();
    await clickAtom();
    expect(picked).toHaveLength(1);
    expect(p.models.measureTool.value).toBeUndefined();
  });

  it('every kind on the canvas (its modes on the chip): picks count to its need, then it is made', async () => {
    for (const [kind, needs] of [
      ['angle', 3],
      ['dihedral', 4],
      ['label', 1],
    ] as const) {
      await p.run('tool.set', { tool: 'measure', args: { kind } });
      const t = p.models.tool.value!;
      expect(t.modes?.arg).toBe('kind');
      expect(t.modes?.options.map(([v]) => v)).toEqual(['distance', 'angle', 'dihedral', 'label']);
      expect(t.args.kind).toBe(kind);
      for (let i = 1; i < needs; i++) {
        await clickAtom();
        expect(p.models.tool.value?.status?.value).toBe(`${i} of ${needs} picked`);
      }
      await clickAtom();
      expect(await kinds()).toContain(kind);
      // Esc ends the tool
      await p.run('tool.clear');
      expect(p.models.tool.value).toBeUndefined();
    }
    expect(await kinds()).toEqual(['angle', 'dihedral', 'label']);
    // the last kind is remembered (the M key): back to distance for the other tests
    await p.run('tool.set', { tool: 'measure', args: { kind: 'distance' } });
    await p.run('tool.clear');
  });

  it('a pick is a command: a host picks as the canvas does; none on: blocked', async () => {
    const blocked = await p.plugin.commands.run('tool.pick', { target: 'A:1.CA' });
    expect(blocked).toMatchObject({ ok: false, code: 'blocked' });
    await p.run('tool.set', { tool: 'measure', args: { kind: 'distance' } });
    await p.run('tool.pick', { target: 'A:1.CA' });
    await p.run('tool.pick', { target: 'A:2.CA' });
    await p.settle();
    expect(await kinds()).toEqual(['distance']);
    // a residue where an atom goes counts (between bounding-sphere centres, as v5): the chip says it, never an error
    const first = await p.plugin.commands.run('tool.pick', { target: 'A:3' });
    expect(first.ok).toBe(true);
    expect(p.models.tool.value?.status?.value).toBe('1 of 2 picked');
    await p.run('tool.pick', { target: 'A:4' });
    await p.settle();
    expect(await kinds()).toEqual(['distance', 'distance']);
    expect(p.models.tool.value?.id).toBe('measure');
  });

  it('an unknown tool is refused, naming those composed; a failed pick without a code is the tool’s', async () => {
    await expect(p.run('tool.set', { tool: 'lasso' })).rejects.toMatchObject({
      code: 'struct.tool.unknown',
      data: { tools: ['measure', 'host-marker'] },
    });
    await p.run('tool.set', { tool: 'host-marker' });
    await expect(p.run('tool.pick', { target: { fail: true } as never })).rejects.toMatchObject({
      code: 'struct.tool.failed',
    });
  });

  it('a tool is view state: on, picks and off add no step but the measurement', async () => {
    const steps = p.models.history.steps.value.length;
    await p.run('tool.set', { tool: 'measure' });
    await clickAtom();
    await p.run('tool.clear');
    expect(p.models.history.steps.value.length).toBe(steps);
    expect((await p.run('tool.clear')).changed).toBe(false);
  });

  it('none named: the last tool with its last kind; on already as asked, nothing changes', async () => {
    await p.run('tool.set', { tool: 'measure', args: { kind: 'angle' } });
    await p.run('tool.clear');
    await p.run('tool.set', {});
    expect(p.models.tool.value).toMatchObject({ id: 'measure', args: { kind: 'angle' } });
    expect((await p.run('tool.set', {})).changed).toBe(false);
  });

  it('`measurement.tool` (M) turns the measure tool on at its last kind, whatever tool was on last', async () => {
    const key = (k: string) => p.plugin.commands.handleKey({ key: k, code: `Key${k.toUpperCase()}` } as KeyboardEvent);
    await p.run('tool.set', { tool: 'measure', args: { kind: 'angle' } });
    await p.run('tool.set', { tool: 'host-marker' });
    await p.run('tool.clear');
    expect(key('m')).toBe(true);
    await p.settle();
    expect(p.models.tool.value).toMatchObject({ id: 'measure', args: { kind: 'angle' } });
    expect((await p.run('measurement.tool')).changed).toBe(false);
  });

  it('`measurement.cancel` from elsewhere turns the measure tool off', async () => {
    await p.run('tool.set', { tool: 'measure' });
    await clickAtom();
    await p.run('measurement.cancel');
    await p.settle();
    expect(p.models.tool.value).toBeUndefined();
  });

  it('a link never picks (not `safe`); a script (an agent) or a host does (plugin › Security › Origins)', async () => {
    await p.run('tool.set', { tool: 'measure' });
    const link = await p.plugin.commands.run('tool.pick', { target: 'A:1.CA' }, { origin: 'link' });
    expect(link.ok).toBe(false);
    expect(p.models.measureTool.value?.picks).toHaveLength(0);
    const script = await p.plugin.commands.run('tool.pick', { target: 'A:1.CA' }, { origin: 'script' });
    expect(script.ok, script.message).toBe(true);
  });
});

describe('a tool on when the plugin goes', () => {
  it('its end runs', async () => {
    const q = await pointerTestPlugin({ features: [Tools, Measurement, HostTools] });
    await q.run('tool.set', { tool: 'host-marker' });
    ended.length = 0;
    await q.dispose();
    expect(ended).toEqual(['ended']);
  });
});
