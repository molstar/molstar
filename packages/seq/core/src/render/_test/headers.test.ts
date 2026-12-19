/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The headers' line (_spec/render-tracks.md "Render", Track headers): the slots in fixed columns, never over each other, a
// state or the "⋯", their x the column's whatever the label; the states beside the label, on a line of their own, or
// marks; a section's line under `section.header` counting each hidden track once; the parts drawn alike in the draw
// lists and their SVG, hit as laid out, the slots only while their track's actions show and never in an export.

import type { Node } from '@molstar/core/repr/tree';
import { createSeqSpec } from '@molstar/seq-core/lang';
import { describe, expect, it } from 'vitest';
import {
  actionColumns,
  bundledTextMetrics,
  drawListsToSvg,
  type Emphasis,
  type HeaderIcon,
  type HeaderParts,
  type HeaderPartsOf,
  hitView,
  recordDrawLists,
  Renderer,
  renderConfig,
  type SectionLayout,
} from '../index.js';
import {
  builtInHeaderStates,
  drawsSectionHeader,
  HeaderMenuName,
  sectionHeaderLine,
  trackHeaderLine,
} from '../headers.js';
import { actionsShown } from '../headers-draw.js';
import { renderSvg } from '../render-svg.js';
import { P53, seeded } from './fixtures.js';
import { settle } from './helpers.js';
import { blocksSpec } from './rings-fixtures.js';

const Text = bundledTextMetrics();
/** A cross: two strokes in the 24-unit box. */
const Cross: HeaderIcon = { commands: [0, 1, 0, 1], points: [4, 4, 20, 20, 4, 20, 20, 4] };

/**
 * A host's entries: two slots and the menu on every track, the built-in states; on a section with a hidden track a slot
 * and a state of its own (the built-ins give a section none: the view draws nothing for a hidden track).
 */
const Host: HeaderPartsOf = (f) => {
  const own = builtInHeaderStates(f);
  if (!f.track)
    return f.hiddenTracks.length
      ? {
          slots: [{ name: 'host:section', label: 'Section', enabled: true }],
          states: [{ name: 'host:note', text: `${f.hiddenTracks.length} hidden`, count: f.hiddenTracks.length }],
          menu: true,
        }
      : undefined;
  return {
    slots: [
      { name: 'seq:hide', label: 'Hide track', icon: Cross, enabled: true },
      { name: 'seq:color', label: 'Color', enabled: false },
    ],
    ...(own?.states ? { states: own.states } : {}),
    menu: true,
  };
};

const Rows = {
  start: [0, 63, 93, 318, 323],
  end: [61, 94, 292, 360, 355],
  id: ['a', 'b', 'c', 'd', 'e'],
  category: ['activation', 'linker', 'binding', 'linker', 'oligomer'],
};
const Filter = '/(except :of (item :category linker))';

/** p53: a letters track, a filtered ranges track (two lines high), a short filtered one, and the tracks `hidden` hides. */
function spec(hidden: readonly string[] = []): Node {
  const b = createSeqSpec();
  const p = b.data.sequence('p', { alphabet: 'protein', letters: P53 });
  const d = b.data.ranges('d', { target: p, rows: Rows });
  b.views.view('main', (v) => {
    const s = v.section('p', { of: p });
    const t = (id: string, params: Record<string, unknown>, layer: Record<string, unknown>) =>
      s.track(id, { ...params, ...(hidden.includes(id) ? { hidden: true } : {}) } as never).layer('l', layer as never);
    t('seq', { label: 'Sequence' }, { type: 'letters', data: p });
    t('dom', { label: 'Domains' }, { type: 'ranges', data: `${d}${Filter}` });
    t('thin', { label: 'Thin', height: 10 }, { type: 'ranges', data: `${d}${Filter}` });
    t('more', { label: 'More domains' }, { type: 'ranges', data: d });
  });
  return b.build();
}

const Size = { width: 720, height: 260 };

async function frame(hidden: readonly string[] = [], headers?: HeaderPartsOf, emphasis?: Emphasis) {
  // a column of 140 px: two slots, the "⋯" and the chips beside the labels (an 80 px one holds one slot, its chips marks)
  const s = await settle(spec(hidden), [], { labelColumn: { min: 140 } });
  const input = { size: Size, settled: true, ...(headers ? { headers } : {}), ...(emphasis ? { emphasis } : {}) };
  return { s, f: await s.frame(input), input };
}

/** Two boxes overlap (their insides). */
const overlap = (a: Box, b: Box) =>
  a.x < b.x + b.width && b.x < a.x + a.width && a.y < b.y + b.height && b.y < a.y + a.height;
interface Box {
  x: number;
  y: number;
  width: number;
  height: number;
}

describe('a header line’s geometry', () => {
  it('slots never overlap each other, a state or the “⋯”; a slot’s x is the column’s, whatever the label and its states', () => {
    const r = seeded(29);
    const words = ['1 filtered', '12 filtered', '1 layer hidden', '3 layers hidden', 'loading', 'x'];
    for (let n = 0; n < 400; n++) {
      const config = renderConfig({
        labelWidth: 80 + Math.floor(r() * 120),
        header: { slots: Math.floor(r() * 5), slotPx: 16 + Math.floor(r() * 8) },
      });
      const slots = Array.from({ length: Math.floor(r() * 5) }, (_, i) => ({
        name: `e:${i}`,
        label: `Entry ${i}`,
        enabled: r() < 0.7,
      }));
      const states = Array.from({ length: Math.floor(r() * 4) }, (_, i) => ({
        name: `s:${i}`,
        text: words[Math.floor(r() * words.length)],
      }));
      const parts: HeaderParts = { slots, states, menu: r() < 0.8 };
      const height = [8, 14, 20, 24, 36, 60][Math.floor(r() * 6)];
      const well = { x: 200, y: 40, width: 400, height };
      const { header } = trackHeaderLine(parts, '/v/s/t', 's', well, config, Text, false);
      const cols = actionColumns(config);
      const boxes: Box[] = [...header.slots, ...(header.menu ? [header.menu] : [])];
      for (let i = 0; i < boxes.length; i++) {
        for (let j = i + 1; j < boxes.length; j++) expect(overlap(boxes[i], boxes[j])).toBe(false);
        for (const s of header.states) expect(overlap(boxes[i], s.box)).toBe(false);
        // inside the label column
        expect(boxes[i].x).toBeGreaterThanOrEqual(config.inset);
        expect(boxes[i].x + boxes[i].width).toBeLessThanOrEqual(config.inset + config.labelWidth + 1e-9);
      }
      // the slots in their columns: the k-th k + 1 slots left of the "⋯" (the first next to it, whatever the line's
      // count), within the columns; the "⋯" at the column's end
      header.slots.forEach((s, k) => {
        expect(s.x).toBe(config.inset + config.labelWidth - (k + 2) * config.header.slotPx);
        expect(s.x).toBeGreaterThanOrEqual(cols.x);
      });
      if (header.menu) expect(header.menu.x).toBe(config.inset + config.labelWidth - config.header.slotPx);
      // a short track: no slots, its states marks
      if (height < config.header.minHeightPx) {
        expect(boxes).toEqual([]);
        expect(header.states.every((s) => s.mark)).toBe(true);
      }
      // every state laid out at most once, in its order; never left of the column (a mark with no room is left out)
      const names = header.states.map((s) => s.name);
      expect(names).toEqual(states.map((s) => s.name).filter((n) => names.includes(n)));
      for (const s of header.states) expect(s.x).toBeGreaterThanOrEqual(config.inset); // the label's room ends before the states beside it
      if (header.label.width > 0)
        for (const s of header.states)
          if (s.y <= header.label.y + header.label.height)
            expect(s.x).toBeGreaterThanOrEqual(header.label.x + header.label.width);
    }
  });

  it('a slot’s x is one column for every track of a view: labels long and short, states or none', async () => {
    const { f } = await frame([], Host);
    const s = f.layout.sections[0];
    const eyes = s.tracks.filter((t) => t.header!.slots.length).map((t) => t.header!.slots[0].x);
    expect(eyes.length).toBe(3);
    expect(new Set(eyes).size).toBe(1);
  });
});

describe('a line reserves only the slots it has (the default 112 px column)', () => {
  const well = { x: 200, y: 40, width: 400, height: 20 };
  const eye = { name: 'seq:hide', label: 'Hide track', enabled: true };
  const palette = { name: 'seq:color', label: 'Color', enabled: true };

  it('a section line with no slots: its "1 hidden" a chip up to the "⋯"; a track with the eye alone: "1 filtered" a chip', () => {
    const config = renderConfig();
    expect(config.labelWidth).toBe(112);
    const section = { address: '/views/main/p' } as never;
    const sh = sectionHeaderLine(
      { states: [{ name: 'seq:hidden-tracks', text: '1 hidden', count: 1 }], menu: true },
      section,
      'p',
      0,
      config,
      Text,
      false,
    );
    expect(sh.states.map((x) => x.mark)).toEqual([false]);
    expect(sh.states[0].box.x + sh.states[0].box.width).toBeLessThanOrEqual(sh.menu!.x);
    const { header } = trackHeaderLine(
      { slots: [eye], states: [{ name: 'seq:filtered', text: '1 filtered', count: 1 }], menu: true },
      '/v/s/t',
      's',
      well,
      config,
      Text,
      false,
    );
    expect(header.states.map((x) => x.mark)).toEqual([false]);
    expect(header.states[0].box.x + header.states[0].box.width).toBeLessThanOrEqual(header.slots[0].x);
  });

  it('the eye in one column whether the line has one slot or two', () => {
    const config = renderConfig();
    const one = trackHeaderLine({ slots: [eye], menu: true }, '/v/s/a', 's', well, config, Text, false).header.slots;
    const oneX = one[0].x;
    const two = trackHeaderLine({ slots: [eye, palette], menu: true }, '/v/s/b', 's', well, config, Text, false).header
      .slots;
    expect(two[0].x).toBe(oneX);
    expect(two[1].x).toBe(oneX - config.header.slotPx);
  });

  it('an 80 px column with actions: the slot leaves the chips no room, the states marks', () => {
    const config = renderConfig({ labelWidth: 80 });
    const { header } = trackHeaderLine(
      { slots: [eye], states: [{ name: 'seq:filtered', text: '1 filtered', count: 1 }], menu: true },
      '/v/s/t',
      's',
      well,
      config,
      Text,
      false,
    );
    expect(header.slots).toHaveLength(1);
    expect(header.states.map((x) => x.mark)).toEqual([true]);
  });
});

describe('the states of a two-line header', () => {
  it('all chips when every one fits the column, else all marks: never a chip beside a mark', () => {
    const states = [
      { name: 'seq:filtered', text: '1 filtered', count: 1 },
      { name: 'seq:hidden-layers', text: '1 layer hidden', count: 1 },
    ];
    const well = { x: 200, y: 40, width: 400, height: 36 };
    const seen = new Set<boolean>();
    for (let labelWidth = 60; labelWidth <= 260; labelWidth += 10) {
      const config = renderConfig({ labelWidth });
      const { header } = trackHeaderLine(
        { slots: [{ name: 'seq:hide', label: 'Hide track', enabled: true }], states, menu: true },
        '/v/s/t',
        's',
        well,
        config,
        Text,
        false,
      );
      const marks = header.states.map((x) => x.mark);
      expect(new Set(marks).size).toBeLessThanOrEqual(1);
      for (const m of marks) seen.add(m);
    }
    // the sweep crosses from marks to chips
    expect([...seen].sort()).toEqual([false, true]);
  });
});

describe('the states beside a label of one line', () => {
  // a state that appears with a hide ("1 layer hidden", `yields`) never cuts its track's label to an ellipsis (FX29): a
  // chip where it fits beside the whole label, else a mark where that fits, else none; a filter chip as before
  it('a state that yields leaves the label whole across the label columns: a chip, a mark, or none', () => {
    const states = [{ name: 'seq:hidden-layers', text: '1 layer hidden', count: 1, yields: true as const }];
    const well = { x: 200, y: 40, width: 400, height: 20 };
    const label = Text.measure(renderConfig({}).labelFont, 'Sequence letters');
    const seen = new Set<string>();
    for (let labelWidth = 60; labelWidth <= 260; labelWidth += 10) {
      const config = renderConfig({ labelWidth });
      const { header } = trackHeaderLine(
        { slots: [{ name: 'seq:hide', label: 'Hide track', enabled: true }], states, menu: true },
        '/v/s/t',
        's',
        well,
        config,
        Text,
        false,
        true,
        label,
      );
      // the label has the room it needs wherever its column holds it
      expect(header.label.width).toBeGreaterThanOrEqual(Math.min(label, config.labelWidth) - 1e-9);
      seen.add(header.states.length ? (header.states[0].mark ? 'mark' : 'chip') : 'none');
    }
    expect([...seen].sort()).toEqual(['chip', 'mark', 'none']);
  });

  it('the state of a filter is a chip or a mark as before, never dropped', () => {
    const states = [{ name: 'seq:filtered', text: '1 filtered', count: 1 }];
    const well = { x: 200, y: 40, width: 400, height: 20 };
    const label = Text.measure(renderConfig({}).labelFont, 'Sequence letters');
    for (let labelWidth = 60; labelWidth <= 260; labelWidth += 20) {
      const { header } = trackHeaderLine(
        { states },
        '/v/s/t',
        's',
        well,
        renderConfig({ labelWidth }),
        Text,
        false,
        true,
        label,
      );
      expect(header.states).toHaveLength(1);
    }
  });
});

describe('the states', () => {
  it('beside the label on a track of one line, on a line of their own on a track of two, marks on a short one', async () => {
    const { f } = await frame([], Host);
    const [seq, dom, thin, more] = f.layout.sections[0].tracks;
    expect(seq.header!.states).toEqual([]);
    expect(more.header!.states).toEqual([]);
    // two lines high: the chip under the label, the label whole
    const chip = dom.header!.states[0];
    expect(chip).toMatchObject({ name: 'seq:filtered', text: '2 filtered', mark: false, x: f.layout.config.inset });
    expect(chip.y).toBeGreaterThan(dom.labelY);
    // short: no slots, the state a mark (its words the card's)
    expect(thin.header!.short).toBe(true);
    expect(thin.header!.slots).toEqual([]);
    expect(thin.header!.states[0]).toMatchObject({ name: 'seq:filtered', mark: true, count: 2 });
  });

  it('no headers given: the built-in states alone, no slots and no “⋯”; the label as before', async () => {
    const { f } = await frame();
    for (const t of f.layout.sections[0].tracks) {
      expect(t.header!.slots).toEqual([]);
      expect(t.header!.menu).toBeUndefined();
      expect(t.header!.actions).toBeUndefined();
    }
    expect(f.layout.sections[0].tracks[1].header!.states[0].text).toBe('2 filtered');
  });
});

describe('the section’s header line (hidden tracks are the application’s: the view draws nothing for them)', () => {
  it('a hidden track adds no line and no chip: the tracks above keep their y, those below move by exactly its height', async () => {
    const ids = ['seq', 'dom', 'thin', 'more'];
    const base = (await frame([])).f.layout.sections[0];
    expect(base.header).toBeUndefined();
    const ys = base.tracks.map((t) => t.box.y);
    for (let i = 0; i < ids.length; i++) {
      const { f } = await frame([ids[i]]);
      const s = f.layout.sections[0];
      expect(s.header).toBeUndefined();
      expect(s.tracks.map((t) => t.track.address.split('/').pop())).toEqual(ids.filter((_, j) => j !== i));
      const height = (i + 1 < ys.length ? ys[i + 1] : base.tracks[i].box.y + base.tracks[i].box.height) - ys[i];
      s.tracks.forEach((t, k) => {
        const j = k < i ? k : k + 1;
        expect(t.box.y).toBeCloseTo(ys[j] - (j > i ? height : 0), 9);
        // no chip about it anywhere
        expect(t.header?.states.map((x) => x.name) ?? []).not.toContain('seq:hidden-tracks');
      });
    }
  });

  it('every subset: no section line, no chip; a section with every track hidden collapses to nothing', async () => {
    const ids = ['seq', 'dom', 'thin', 'more'];
    for (let mask = 0; mask < 16; mask++) {
      const hidden = ids.filter((_, i) => mask & (1 << i));
      const { f } = await frame(hidden);
      const s = f.layout.sections[0];
      expect(s.tracks.length).toBe(4 - hidden.length);
      expect(s.header).toBeUndefined();
      if (!s.tracks.length) expect(s.height).toBe(0);
    }
  });

  it('`section.header`: `always` draws a line for every section, `none` never', () => {
    const config = (h: 'always' | 'none' | 'auto') => renderConfig({ section: { header: h } });
    const empty = { section: {} as never, filtered: [], hiddenLayers: [], hiddenTracks: [] };
    expect(builtInHeaderStates(empty)).toBeUndefined();
    const line = sectionHeaderLine(undefined, { address: '/v/s' } as never, 's', 30, config('always'), Text, false);
    expect(line).toMatchObject({
      line: { y: 30, height: 20 },
      slots: [],
      states: [],
      hit: { target: 'section-header' },
    });
    const slotted: HeaderParts = { slots: [{ name: 'host:x', label: 'X', enabled: true }] };
    const stated: HeaderParts = { states: [{ name: 'host:y', text: 'y' }], menu: true };
    expect(drawsSectionHeader(undefined, config('always'))).toBe(true);
    expect(drawsSectionHeader(undefined, config('auto'))).toBe(false);
    // `auto`: a section entry with a slot only; a state or a menu-only entry draws no line
    expect(drawsSectionHeader(stated, config('auto'))).toBe(false);
    expect(drawsSectionHeader(slotted, config('auto'))).toBe(true);
    expect(drawsSectionHeader(slotted, config('none'))).toBe(false);
  });
});

describe('drawn alike, hit as laid out', () => {
  it('a label the actions cut ends in an ellipsis on their backdrop; one they leave whole has none (F13)', async () => {
    const lit = async (min: number) => {
      const s = await settle(spec(), [], { labelColumn: { min }, header: { actions: { show: 'always' } } });
      const f = await s.frame({ size: Size, settled: true, headers: Host });
      const tracks = f.layout.sections[0].tracks.filter((t) => t.header?.actions);
      const cut = tracks.filter((t) => f.layout.config.inset + t.labelWidth > t.header!.actions!.x - 2).length;
      return { n: tracks.length, cut, marks: recordDrawLists(f.lists, ['tip']).match(/"…"/g)?.length ?? 0 };
    };
    // the least column (80 px): every label runs under its slots, each cut drawn with its ellipsis
    const narrow = await lit(80);
    expect(narrow.cut).toBeGreaterThan(0);
    expect(narrow.marks).toBe(narrow.cut);
    // a column with room: nothing cut, no ellipsis
    expect(await lit(200)).toMatchObject({ cut: 0, marks: 0 });
  });

  it('the draw lists and their SVG draw the states, and the actions of the hovered track only (two consumers)', async () => {
    const { s, f, input } = await frame(['more'], Host);
    const sec = f.layout.sections[0];
    const dom = sec.tracks[1];
    const slot = dom.header!.slots[0];
    // at rest: the states drawn (the section's chip, the track's), no slot
    const rest = recordDrawLists(f.lists, ['labels', 'tip']);
    expect(rest).toContain('"1 hidden"');
    expect(rest).toContain('"2 filtered"');
    expect(rest).not.toMatch(/^pass tip[\s\S]*path/m);
    // a hover on the slot (a finger's: the track's label line tapped first, its actions show): the actions drawn over
    // the label column in the tip pass, the hovered slot in the accent
    const label = hitView(f.layout, slot.x + slot.width / 2, slot.y + slot.height / 2, true)!;
    expect(label).toBe(dom.header!.hit);
    const hit = hitView(f.layout, slot.x + slot.width / 2, slot.y + slot.height / 2, true, label)!;
    expect(hit).toMatchObject({ target: 'header-slot', state: 'seq:hide', layer: dom.track.address, section: 'p' });
    expect(hit).toBe(slot.hit);
    const hovered = s.renderer.frame({ ...input, emphasis: { hover: hit } });
    const tip = recordDrawLists(hovered.lists, ['tip']);
    expect(tip.match(/^path /gm)).toHaveLength(1);
    expect(tip).toContain('"C"');
    const svg = drawListsToSvg(hovered.lists);
    expect(svg).toContain('2 filtered');
    expect(svg).toContain('1 hidden');
    expect(svg.match(/<path /g)?.length).toBeGreaterThan(0);
    // the other tracks' actions are not drawn: one backdrop, two slots and three dots
    expect(tip.match(/^rect /gm)).toHaveLength(1 + 3);
  });

  it('F9: a pressed slot is drawn at rest, the others hidden; one at a time; hit at rest; the hover draws all', async () => {
    // the host's one pressed action: the second track's `seq:hide` (the track the structure is colored by)
    const pressed: HeaderPartsOf = (f) => {
      const parts = Host(f);
      if (!parts?.slots || f.track?.label !== 'Domains') return parts;
      return { ...parts, slots: parts.slots.map((p) => (p.name === 'seq:hide' ? { ...p, pressed: true } : p)) };
    };
    const { s, f, input } = await frame([], pressed);
    const sec = f.layout.sections[0];
    const dom = sec.tracks.find((t) => t.track.label === 'Domains')!;
    const slot = dom.header!.slots.find((x) => x.part.name === 'seq:hide')!;
    // at rest: exactly the pressed slot's ground (a long label is not overprinted), its icon and its underline in the
    // accent; no actions' backdrop, no dots, no other slot
    const rest = recordDrawLists(f.lists, ['tip']);
    expect(rest.match(/^path /gm)).toHaveLength(1);
    expect(rest.match(/^rect /gm)).toHaveLength(2);
    // a finger hits at rest what is drawn: the pressed slot, not the "⋯"
    const at = (x: { x: number; width: number; y: number; height: number }) =>
      hitView(f.layout, x.x + x.width / 2, x.y + x.height / 2, true);
    expect(at(slot)).toBe(slot.hit);
    expect(at(dom.header!.menu!)).toBe(dom.header!.hit);
    // a hover on its header: every slot drawn (the pressed one too, once)
    const label = hitView(f.layout, f.layout.config.inset + 2, dom.labelY - 4)!;
    const shown = recordDrawLists(s.renderer.frame({ ...input, emphasis: { hover: label } }).lists, ['tip']);
    expect(shown.match(/^path /gm)).toHaveLength(1);
    expect(shown.match(/^rect /gm)).toHaveLength(1 + 3 + 1);
    // none pressed: nothing drawn at rest (as before)
    const plain = await frame([], Host);
    expect(recordDrawLists(plain.f.lists, ['tip'])).not.toMatch(/^(path|rect) /m);
  });

  it('a hover on a track’s label line shows its actions, on its data not; the cursor on its header too; `always` and `never`', async () => {
    const { s, f, input } = await frame([], Host);
    const t = f.layout.sections[0].tracks[0];
    const tipPaths = (e: Emphasis) => recordDrawLists(s.renderer.frame({ ...input, emphasis: e }).lists, ['tip']);
    const data = hitView(f.layout, t.box.x + 40, t.box.y + t.box.height / 2)!;
    expect(data.layer.startsWith(t.track.address)).toBe(true);
    // data hover: no actions (a scrub across the data must not cut the label to an ellipsis)
    expect(tipPaths({ hover: data })).not.toMatch(/^path /m);
    expect(actionsShown(t.track.address, 'p', { hover: data }, f.layout.config)).toBe(false);
    // an open menu keeps them while the pointer is elsewhere
    expect(tipPaths({ menu: t.track.address })).toMatch(/^path /m);
    expect(tipPaths({ cursor: { system: '/data/p', position: 0, part: 'header', track: t.track.address } })).toMatch(
      /^path /m,
    );
    const label = hitView(f.layout, f.layout.config.inset + 2, t.labelY - 4)!;
    expect(label).toMatchObject({ target: 'header-label', layer: t.track.address, section: 'p' });
    expect(label.state).toBeUndefined();
    expect(tipPaths({ hover: label })).toMatch(/^path /m);
    expect(tipPaths({})).not.toMatch(/^path /m);
    // `always`: every track's actions at rest; `never`: none laid out (the menu only), the states beside the labels
    const at = async (show: 'always' | 'never') => {
      const r = await settle(spec(), [], { labelColumn: { min: 140 }, header: { actions: { show } } });
      return r.frame({ ...input, emphasis: {} });
    };
    const always = await at('always');
    expect(recordDrawLists(always.lists, ['tip']).match(/^path /gm)).toHaveLength(3);
    const never = await at('never');
    expect(recordDrawLists(never.lists, ['tip'])).not.toMatch(/^(path|rect) /m);
    for (const x of never.layout.sections[0].tracks) expect(x.header!.slots).toEqual([]);
  });

  it('a state’s hit names its entry, its track and its count; the section’s line is `section-header`', async () => {
    const { f } = await frame(['more'], Host);
    const sec: SectionLayout = f.layout.sections[0];
    for (const t of sec.tracks)
      for (const st of t.header!.states) {
        const h = hitView(f.layout, st.box.x + st.box.width / 2, st.box.y + st.box.height / 2);
        expect(h).toMatchObject({ target: 'header-state', state: st.name, layer: t.track.address, count: st.count });
      }
    const chip = sec.header!.states[0];
    expect(hitView(f.layout, chip.box.x + 1, chip.box.y + chip.box.height / 2)).toMatchObject({
      target: 'header-state',
      state: 'host:note',
      layer: '/views/main/p',
      count: 1,
    });
    const line = sec.header!.line;
    expect(hitView(f.layout, line.x + 2, line.y + line.height / 2)).toBe(sec.header!.hit);
    // the "⋯" names the menu: a mouse's hit at once, a finger's while its track's actions show
    const t0 = sec.tracks[0];
    const menu = t0.header!.menu!;
    const mx = menu.x + 2;
    const my = menu.y + menu.height / 2;
    expect(hitView(f.layout, mx, my)).toMatchObject({ state: HeaderMenuName });
    expect(hitView(f.layout, mx, my, true)).toBe(t0.header!.hit);
    expect(hitView(f.layout, mx, my, true, t0.header!.hit)).toMatchObject({ state: HeaderMenuName });
  });

  it('a mouse hits a slot with no hover before it (or another line’s); a finger only while its actions show; `always`', async () => {
    const { f } = await frame([], Host);
    const t = f.layout.sections[0].tracks[0];
    const slot = t.header!.slots[0];
    const x = slot.x + slot.width / 2;
    const y = slot.y + slot.height / 2;
    // a mouse: nothing hovered, or another track's line hovered (a press before the hover's frame): the slot
    expect(hitView(f.layout, x, y)).toMatchObject({ target: 'header-slot', state: 'seq:hide' });
    expect(hitView(f.layout, x, y, false, f.layout.sections[0].tracks[1].header!.hit)).toMatchObject({
      target: 'header-slot',
    });
    // a finger: nothing hovered, or another track's line: no slot (a tap on the label reveals them)
    expect(hitView(f.layout, x, y, true)).toMatchObject({ target: 'header-label' });
    expect(hitView(f.layout, x, y, true, f.layout.sections[0].tracks[1].header!.hit)).toMatchObject({
      target: 'header-label',
    });
    const s = await settle(spec(), [], { labelColumn: { min: 140 }, header: { actions: { show: 'always' } } });
    const always = await s.frame({ size: Size, settled: true, headers: Host });
    const a = always.layout.sections[0].tracks[0].header!.slots[0];
    expect(hitView(always.layout, a.x + 2, a.y + a.height / 2)).toMatchObject({
      target: 'header-slot',
      state: 'seq:hide',
    });
  });

  it('EC-146: a header’s hover lights none of the track’s items: the hover and selection passes draw nothing for it', async () => {
    const { s, f, input } = await frame([], Host);
    const slot = f.layout.sections[0].tracks[1].header!.slots[0];
    const none = recordDrawLists(s.renderer.frame({ ...input, emphasis: {} }).lists, ['hover', 'highlight']);
    const over = recordDrawLists(s.renderer.frame({ ...input, emphasis: { hover: slot.hit } }).lists, [
      'hover',
      'highlight',
    ]);
    expect(over).toBe(none);
  });

  it('a host’s DOM parts (`hosted`): the chrome draws no state, slot or "⋯" over their boxes; an export its states', async () => {
    const hosted: HeaderPartsOf = (f) => {
      const p = Host(f);
      return p && { ...p, hosted: true };
    };
    const { s, f, input } = await frame(['more'], hosted);
    const sec = f.layout.sections[0];
    const dom = sec.tracks[1];
    // laid out as the canvas's (the boxes the parts are placed over)
    expect(dom.header!.hosted).toBe(true);
    expect(dom.header!.slots.length).toBeGreaterThan(0);
    expect(dom.header!.states.length).toBeGreaterThan(0);
    const slot = dom.header!.slots[0];
    const hover = { hover: { ...slot.hit } };
    const lists = s.renderer.frame({ ...input, emphasis: hover }).lists;
    const drawn = recordDrawLists(lists, ['labels', 'tip']);
    expect(drawn).not.toContain('"2 filtered"');
    expect(drawn).not.toContain('"1 hidden"');
    expect(recordDrawLists(lists, ['tip'])).not.toMatch(/^(path|rect) /m);
    const out = await renderSvg(spec(['more']), { size: { width: 720, height: 200 }, headers: hosted });
    expect(out.svg).toContain('2 filtered');
  });

  it('an export draws the states, never the slots; `header.states.export: none` leaves the states out', async () => {
    const out = await renderSvg(spec(['more']), {
      size: { width: 720, height: 200 },
      headers: Host,
      emphasis: { hover: { layer: '/views/main/p/dom', section: 'p', system: '', target: 'header-label' } },
    });
    expect(out.svg).toContain('2 filtered');
    expect(out.svg).toContain('1 hidden');
    expect(recordDrawLists(out.lists, ['tip'])).not.toMatch(/^(path|rect) /m);
    const bare = await renderSvg(spec(['more']), {
      size: { width: 720, height: 200 },
      config: renderConfig({ header: { states: { export: 'none' } } }),
    });
    expect(bare.svg).not.toContain('2 filtered');
    expect(bare.svg).not.toContain('1 hidden');
  });
});

describe('where a header draws no parts', () => {
  it('the built-in `seq:hidden-layers`: "1 layer hidden", "2 layers hidden", hit as its entry', async () => {
    const b = createSeqSpec();
    const p = b.data.sequence('p', { alphabet: 'protein', letters: P53 });
    const d = b.data.ranges('d', { target: p, rows: Rows });
    b.views.view('main', (v) => {
      const s = v.section('p', { of: p });
      s.track('one', { label: 'One' }, (t) => {
        t.layer('a', { type: 'ranges', data: d });
        t.layer('b', { type: 'ranges', data: d, hidden: true } as never);
      });
      s.track('two', { label: 'Two' }, (t) => {
        t.layer('a', { type: 'ranges', data: d, hidden: true } as never);
        t.layer('b', { type: 'ranges', data: d, hidden: true } as never);
        t.layer('c', { type: 'letters', data: p });
      });
    });
    const s = await settle(b.build(), [], { labelColumn: { min: 140 } });
    const f = await s.frame({ size: Size, settled: true });
    const [one, two] = f.layout.sections[0].tracks;
    expect(one.header!.states).toMatchObject([{ name: 'seq:hidden-layers', text: '1 layer hidden', count: 1 }]);
    expect(two.header!.states).toMatchObject([{ name: 'seq:hidden-layers', text: '2 layers hidden', count: 2 }]);
    const st = two.header!.states[0];
    expect(hitView(f.layout, st.box.x + 2, st.box.y + st.box.height / 2)).toMatchObject({
      target: 'header-state',
      state: 'seq:hidden-layers',
      layer: two.track.address,
      count: 2,
    });
  });

  it('a rows track draws no states and gives no label hit: its tree and rows are hit as before', async () => {
    const b = createSeqSpec();
    const aln = b.data.alignment('aln', {
      alphabet: 'protein',
      rows: { label: ['A', 'B', 'C'], letters: ['MVLSPA', 'MVHLTP', 'MGLSDG'] },
    });
    b.views.view('v', (v) =>
      v.section('s', { of: aln }, (s) =>
        s.track('rows', { label: '' }, (t) => t.layer('r', { type: 'rows', data: aln } as never)),
      ),
    );
    const s = await settle(b.build());
    // a host giving every track a state, slots and the menu
    const bound: HeaderPartsOf = (x) =>
      x.track ? { ...Host(x), states: [{ name: 'host:bound', text: 'bound' }] } : undefined;
    const f = await s.frame({ size: Size, settled: true, headers: bound });
    const t = f.layout.sections[0].tracks[0];
    expect(t.header!.states).toEqual([]);
    expect(t.header!.slots).toEqual([]);
    expect(t.header!.hit).toBeUndefined();
    expect(recordDrawLists(f.lists, ['labels'])).not.toContain('"bound"');
    const h = hitView(f.layout, f.layout.config.inset + 4, t.box.y + 30);
    expect(h?.target).not.toBe('header-label');
    expect(h?.target).not.toBe('header-state');
  });

  it('a navigator’s picture lays out no headers; a column too narrow for a mark leaves it out, never left of it', async () => {
    const { s } = await frame(['more'], Host);
    const picture = new Renderer({ ...s.renderer.options, picture: true });
    const f = picture.frame({ size: Size, settled: true, headers: Host });
    expect(f.layout.sections[0].header).toBeUndefined();
    for (const t of f.layout.sections[0].tracks) expect(t.header).toBeUndefined();
    // a label column of 24 px: no room for the states: none left of the column
    const config = renderConfig({ labelWidth: 24 });
    const parts: HeaderParts = {
      states: [
        { name: 'a', text: '12 filtered' },
        { name: 'b', text: '3 layers hidden' },
        { name: 'c', text: 'x' },
        { name: 'd', text: 'y' },
      ],
      menu: true,
    };
    const well = { x: 40, y: 0, width: 400, height: 20 };
    const { header } = trackHeaderLine(parts, '/v/s/t', 's', well, config, Text, false);
    expect(header.label.width).toBe(0);
    for (const st of header.states) expect(st.x).toBeGreaterThanOrEqual(config.inset);
  });

  it('a stack of blocks: each track’s states drawn and hit once, on its first row', async () => {
    const bound: HeaderPartsOf = (f) => (f.track ? { states: [{ name: 'host:bound', text: 'bound' }] } : undefined);
    const s = await settle(blocksSpec({ arrange: 'stack' }));
    const f = await s.frame({ size: { width: 800, height: 600 }, settled: true, headers: bound });
    const sec = f.layout.sections[0];
    const labels = recordDrawLists(f.lists, ['labels']);
    // a chip where it fits beside the whole label (FX29), else a mark: one state a track either way
    expect(labels.match(/^text "bound" /gm) ?? []).toHaveLength(
      sec.tracks.filter((t) => t.header!.states.some((x) => !x.mark)).length,
    );
    for (const t of sec.tracks) {
      expect(t.header!.states).toHaveLength(1);
      const st = t.header!.states[0];
      expect(hitView(f.layout, st.box.x + 2, st.box.y + st.box.height / 2)).toMatchObject({
        target: 'header-state',
        layer: t.track.address,
      });
    }
  });
});
