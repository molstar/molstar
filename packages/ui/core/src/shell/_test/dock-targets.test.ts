/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { domView } from '../../dom/index.js';
import {
  type DockBoxes,
  type DockDragged,
  type DockZone,
  dockTargets,
  EdgeBandPx,
  GuideGapPx,
  GuidePx,
  hitZone,
} from '../dock-targets.js';
import { findView, type Rect, railGroup, type ShellLayout, type ViewMoves } from '../layout.js';
import { DefaultShellLabels } from '../shell-labels.js';
import { ShellModel, type ShellViewDef } from '../shell-model.js';
import { standardParts } from '../standard-parts.js';

// The targets a drag offers (shell §3.10, docking L3), over a fixed geometry: a shell 1000 × 600; the left group 0–240
// (its tabs a row on top, 90 px each); the main area 240–620 (the content in it); the rail's group 620–960; the rail
// 960–1000 (its view buttons 32 px apart from 8).

const R = (x: number, y: number, width: number, height: number): Rect => ({ x, y, width, height });
const Shell = R(0, 0, 1000, 600);
const Main = R(240, 0, 380, 600);

const view = (id: string, extra: Partial<ShellViewDef> = {}): ShellViewDef => ({
  id,
  title: id[0].toUpperCase() + id.slice(1),
  icon: 'file',
  render: domView(() => document.createElement('div')),
  ...extra,
});

/** Files and Properties at the left, Notes and Outline in the rail's group. */
function layout(moves: Record<string, ViewMoves> = {}): { shell: ShellModel; l: ShellLayout; left: string } {
  const shell = new ShellModel({ parts: standardParts(), moves: 'all' });
  shell.registerViews([
    view('files', { home: 'left', moves: moves.files }),
    view('properties', { home: 'left', moves: moves.properties }),
    view('notes', { moves: moves.notes }),
    view('outline', { moves: moves.outline }),
  ]);
  const l = shell.layout.value;
  return { shell, l, left: findView(l, 'files')!.group.id };
}

function boxes(l: ShellLayout, left: string, extra: Partial<DockBoxes> = {}): DockBoxes {
  const rail = railGroup(l)!;
  const leftBox = R(0, 0, 240, 600);
  return {
    shell: Shell,
    main: Main,
    content: Main,
    groups: [
      {
        id: left,
        box: leftBox,
        strip: { box: R(0, 0, 240, 32), tabs: [R(0, 0, 90, 32), R(90, 0, 90, 32)], refs: ['files', 'properties'] },
      },
      { id: rail.id, box: R(620, 0, 340, 600) },
    ],
    rail: { box: R(960, 0, 40, 600), tabs: [R(960, 8, 40, 32), R(960, 40, 40, 32)], refs: ['notes', 'outline'] },
    edges: { left: leftBox, right: R(620, 0, 340, 600) },
    ...extra,
  };
}

function zonesOf(dragged: DockDragged, moves: Record<string, ViewMoves> = {}, extra: Partial<DockBoxes> = {}) {
  const { shell, l, left } = layout(moves);
  const zones = dockTargets(l, dragged, boxes(l, left, extra), {
    rules: { moves: (r) => shell.view(r)?.moves },
    title: (r) => shell.view(r)?.title ?? r,
  });
  return { zones, l, left };
}

const files: DockDragged = { kind: 'view', ref: 'files' };
const at = (zones: DockZone[], x: number, y: number, guidesOnly = false) => zones[hitZone(zones, x, y, guidesOnly)];
const labelAt = (zones: DockZone[], x: number, y: number, guidesOnly = false) => at(zones, x, y, guidesOnly)?.label;
const centre = (r: Rect): [number, number] => [r.x + r.width / 2, r.y + r.height / 2];

/** The guides' centres: the left group's compass at 120 × 300, the rail group's at 790 × 300, the content's at 430 × 300. */
const step = GuidePx + GuideGapPx;

describe('dockTargets', () => {
  it('offers each kind: the compasses, the edges, the strips, the rail, the content', () => {
    const { zones } = zonesOf(files);
    const kinds = new Set(zones.map((z) => z.target.kind));
    expect([...kinds].sort()).toEqual(['band', 'edge', 'float', 'region', 'split', 'tab']);
    // The rail group's compass: four splits and the join.
    expect(zones.filter((z) => z.owner === railGroup(layout().l)!.id && z.guide).length).toBe(5);
    expect(zones.filter((z) => z.pictogram === 'rail').length).toBe(1);
    expect(zones.filter((z) => z.target.kind === 'edge').map((z) => z.pictogram)).toEqual([
      'edge-left',
      'edge-right',
      'edge-bottom',
    ]);
  });

  it('names each in ShellLabels’ words', () => {
    const { zones } = zonesOf(files);
    const labels = zones.map((z) => z.label);
    expect(labels).toContain('Split right of Notes');
    expect(labels).toContain('Above Notes');
    expect(labels).toContain('Below Notes');
    expect(labels).toContain('Into the rail, at the end');
    expect(labels).toContain('Into the rail, before Outline');
    expect(labels).toContain('Window');
    expect(labels).toContain('Above the content');
    // The left column is there: a new group in it; none at the bottom yet.
    expect(labels).toContain('New group in the left column');
    expect(labels).toContain('New group at the bottom');
    expect(DefaultShellLabels.dockEdge('left', false)).toBe('New column at the left');
    // each case: a column made or not, the bottom absent, one group (joined), several groups
    const d = DefaultShellLabels.dockEdge;
    expect(d('right', true)).toBe('New group in the right column');
    expect(d('right', false)).toBe('New column at the right');
    expect(d('bottom', false)).toBe('New group at the bottom');
    expect(d('bottom', true, true)).toBe('Join the bottom group');
    expect(d('bottom', true, false)).toBe('New group in the bottom');
    expect(DefaultShellLabels.dockJoin('Outline')).toBe('Join Outline');
    expect(DefaultShellLabels.dockGroup('Files', 2)).toBe('Files and 2 more');
  });

  it('a rail button dragged: the left group’s join and its strip’s carets', () => {
    const { zones } = zonesOf({ kind: 'view', ref: 'outline' });
    expect(labelAt(zones, 120, 300)).toBe('Join Files');
    expect(labelAt(zones, 100, 16)).toBe('Join Files, before Properties');
    expect(labelAt(zones, 200, 16)).toBe('Join Files');
  });

  it('hits a guide first, then a band, then a strip, then a group’s edge, then its centre', () => {
    const { zones } = zonesOf({ kind: 'view', ref: 'outline' });
    // The left group's compass: its split below is a guide over the group's centre area.
    expect(labelAt(zones, 120, 300 + step)).toBe('Below Files');
    expect(at(zones, 120, 300 + step).guide).toBeDefined();
    // The bottom band (568–600) wins over the left group's bottom edge (520–600) within it.
    expect(at(zones, 100, 590).target).toEqual({ kind: 'edge', home: 'bottom' });
    // Just above it, the group's bottom edge.
    expect(labelAt(zones, 100, 550)).toBe('Below Files');
    // The strip (0–32) over the group's top edge.
    expect(at(zones, 100, 16).target.kind).toBe('tab');
    // The left column's own sides would put a group outside the edge containers: refused, no area (its centre).
    expect(zones.find((z) => z.label === 'Split left of Files')?.refused).toBe('nowhere');
    expect(labelAt(zones, 50, 300)).toBe('Join Files');
    expect(labelAt(zones, 10, 300)).toBe('New group in the left column');
    // Its centre.
    expect(labelAt(zones, 120, 200)).toBe('Join Files');
    // The content: its edge, then its centre (a window at the pointer).
    expect(labelAt(zones, 250, 300)).toBe('Split left of the content');
    expect(at(zones, 430, 200).atPointer).toBe(true);
  });

  it('the rail’s slot: a guide under its last view button, the view at the rail’s end', () => {
    const { zones } = zonesOf(files);
    const slot = zones.find((z) => z.pictogram === 'rail')!;
    expect(slot.guide).toEqual(R(964, 40 + 32 + GuideGapPx, 32, 32));
    expect(labelAt(zones, ...centre(slot.guide!))).toBe('Into the rail, at the end');
    expect(at(zones, ...centre(slot.guide!)).target).toEqual({
      kind: 'tab',
      group: railGroup(layout().l)!.id,
      index: 2,
    });
  });

  it('the rail’s slot with its column folded (no box for its group)', () => {
    const { l, left } = layout();
    const b = boxes(l, left);
    const zones = dockTargets(l, files, { ...b, groups: b.groups.slice(0, 1) });
    expect(zones.some((z) => z.pictogram === 'rail')).toBe(true);
  });

  it('the right band starts under the rail’s buttons; its guide beside the rail, never over it', () => {
    const { zones } = zonesOf(files);
    const right = zones.find((z) => z.pictogram === 'edge-right')!;
    expect(right.hit.y).toBe(40 + 2 * 32);
    expect(right.hit.x).toBe(1000 - EdgeBandPx);
    expect(right.guide!.x + right.guide!.width).toBeLessThanOrEqual(960);
  });

  it('refuses a place the view may not take, with its reason, and gives it no area', () => {
    const { zones } = zonesOf(files, { files: { region: false } });
    const sides = zones.filter((z) => z.target.kind === 'region');
    expect(sides.every((z) => z.refused === 'cannotMove' && z.reason === 'Files cannot go there')).toBe(true);
    // Over the content's left edge: its Window, not the refused side.
    expect(at(zones, 250, 300).atPointer).toBe(true);
    // On the refused guide itself: the refused zone (a drop there moves nothing).
    expect(at(zones, 430 - step, 300).refused).toBe('cannotMove');
  });

  it('refuses a join a view that stands alone refuses, both ways', () => {
    const alone = zonesOf(files, { files: { join: false } }).zones;
    expect(alone.find((z) => z.label === 'Into the rail, at the end')?.refused).toBe('standsAlone');
    expect(alone.find((z) => z.label === 'Into the rail, at the end')?.reason).toBe('Files keeps a group of its own');
    const taken = zonesOf({ kind: 'view', ref: 'outline' }, { files: { join: false } }).zones;
    expect(taken.find((z) => z.label === 'Join Files')?.refused).toBe('standsAlone');
  });

  it('a group under MinGroupSize offers no split; its join stays', () => {
    const { l, left } = layout();
    const b = boxes(l, left);
    const narrow = { ...b, groups: [{ ...b.groups[0], box: R(0, 0, 150, 600) }, b.groups[1]] };
    const zones = dockTargets(l, { kind: 'view', ref: 'outline' }, narrow);
    const splits = zones.filter((z) => z.target.kind === 'split' && z.owner === left);
    expect(
      splits
        .filter(
          (z) =>
            z.target.kind === 'split' && 'side' in z.target && z.target.side !== 'top' && z.target.side !== 'bottom',
        )
        .every((z) => z.refused === 'tooSmall'),
    ).toBe(true);
    expect(zones.find((z) => z.label === 'Join Files')?.refused).toBeUndefined();
  });

  it('its own group’s join is refused (no change); no caret next to itself', () => {
    const { zones } = zonesOf(files);
    expect(zones.find((z) => z.pictogram === 'join' && z.label === 'Join Files')?.refused).toBe('unchanged');
    expect(zones.some((z) => z.label === 'Join Files, before Files')).toBe(false);
    expect(zones.some((z) => z.label === 'Join Files, before Properties')).toBe(false);
  });

  it('a group dragged: never onto itself', () => {
    const { zones, left } = zonesOf({ kind: 'group', id: layout().left });
    expect(zones.some((z) => z.owner === left)).toBe(false);
  });

  it('guidesOnly: a guide or nothing (a window’s drag)', () => {
    const { zones } = zonesOf(files);
    expect(hitZone(zones, 790, 200, true)).toBe(-1);
    expect(labelAt(zones, 790 + step, 300, true)).toBe('Split right of Notes');
  });

  it('a compass guide shows only over its group: the rail group’s guide is not hit over the content', () => {
    const { zones } = zonesOf(files);
    // the content's centre guide, not a group's
    expect(at(zones, 430, 300).pictogram).toBe('window');
  });
});

describe('dockTargets: the bands (shell §3.10)', () => {
  it('a view’s drag: the content compass’s outer guide at each edge, a guide only; a refused edge greyed with its reason', () => {
    const { shell, l, left } = layout();
    const zones = dockTargets(l, files, boxes(l, left), {
      title: (r) => shell.view(r)?.title ?? r,
      bandRefusal: (r, edge) => (edge === 'left' ? `${r} not left` : undefined),
    });
    const bands = zones.filter((z) => z.target.kind === 'band');
    expect(bands.map((z) => z.pictogram)).toEqual(['band-left', 'band-right', 'band-top', 'band-bottom']);
    expect(bands.map((z) => z.label)).toEqual([
      'Band at the left',
      'Band at the right',
      'Band at the top',
      'Band at the bottom',
    ]);
    // two steps from the content's centre (430 × 300); no area
    const top = bands.find((z) => z.target.kind === 'band' && z.target.edge === 'top')!;
    expect(centre(top.guide!)).toEqual([430, 300 - 2 * step]);
    for (const z of bands) expect(z.hit.width).toBe(0);
    // its preview: a strip along that edge of the content (the default size, under the cap)
    expect(top.preview).toEqual(R(240, 0, 380, 96));
    const leftBand = bands[0];
    expect(leftBand.refused).toBe('notAtEdge');
    expect(leftBand.reason).toBe('files not left');
    expect(leftBand.preview).toEqual(R(240, 0, 96, 600));
    expect(hitZone(zones, ...centre(top.guide!))).toBe(zones.indexOf(top));
  });

  it('a group’s drag offers no band (a band holds one view)', () => {
    const { zones } = zonesOf({ kind: 'group', id: layout().left });
    expect(zones.some((z) => z.target.kind === 'region')).toBe(true);
    expect(zones.some((z) => z.target.kind === 'band')).toBe(false);
  });
});

describe('dockTargets: windows over windows', () => {
  it('a window covering a lower one’s tab strip takes the point: by stacking first, then kind', () => {
    const { shell, left } = layout();
    shell.move('notes', { kind: 'float', rect: R(0, 0, 200, 200) });
    shell.move('properties', { kind: 'float', rect: R(100, 0, 200, 200) });
    const l = shell.layout.value;
    const [lower, upper] = [...l.windows].sort((a, b) => a.z - b.z).map((w) => w.group.id);
    expect(findView(l, 'properties')!.group.id).toBe(upper);
    const base = boxes(l, left);
    const zones = dockTargets(
      l,
      { kind: 'view', ref: 'files' },
      {
        ...base,
        groups: [
          base.groups[0],
          // The lower window with its tab strip (as if it held tabs); the upper one over its right half.
          {
            id: lower,
            box: R(240, 0, 200, 200),
            strip: { box: R(240, 0, 200, 32), tabs: [R(240, 0, 90, 32)], refs: ['notes'] },
          },
          { id: upper, box: R(340, 0, 200, 200) },
        ],
      },
      { rules: {}, title: (r) => r },
    );
    // Over the upper window, on the lower one's strip (hidden under it): the upper window's.
    const i = hitZone(zones, 400, 16);
    expect(i).toBeGreaterThanOrEqual(0);
    const t = zones[i].target;
    expect(t.kind === 'tab' ? t.group : t.kind).toBe(upper);
    // The lower window's strip where it shows: its caret.
    const j = hitZone(zones, 260, 16);
    const u = zones[j].target;
    expect(u.kind === 'tab' ? u.group : u.kind).toBe(lower);
  });
});

describe('dockTargets: every refused zone says why', () => {
  const moves: Record<string, ViewMoves>[] = [
    {},
    { files: { join: false } },
    { notes: { join: false }, files: { homes: ['left'] } },
    { files: { float: false, docked: false } as ViewMoves },
    { outline: { region: false, float: false } as ViewMoves },
  ];
  const draggeds: DockDragged[] = [
    { kind: 'view', ref: 'files' },
    { kind: 'view', ref: 'properties' },
    { kind: 'view', ref: 'notes' },
    { kind: 'view', ref: 'outline' },
  ];
  it('a refused zone has a non-empty reason (an unchanged place is no zone)', () => {
    const bad: string[] = [];
    for (const m of moves)
      for (const d of draggeds)
        for (const z of zonesOf(d, m).zones)
          if (z.refused && !z.reason) bad.push(`${JSON.stringify(m)} ${JSON.stringify(d)} ${z.label} (${z.refused})`);
    expect(bad).toEqual([]);
  });
});

describe('the guides keep clear of the stage’s chrome (docking L3)', () => {
  const meets = (a: Rect, b: Rect) =>
    a.x < b.x + b.width && b.x < a.x + a.width && a.y < b.y + b.height && b.y < a.y + a.height;
  const contentGuides = (zones: DockZone[]) => zones.filter((z) => z.owner === 'content' && z.guide);

  it('a content narrower than its compass: the compass is shifted clear of the chrome, inside the shell', () => {
    // 150 px wide (the compass is 192): the chip spans the content across its middle
    const chip = R(300, 250, 190, 100);
    const { zones } = zonesOf({ kind: 'view', ref: 'files' }, {}, { content: R(320, 0, 150, 600), avoid: [chip] });
    for (const z of contentGuides(zones)) {
      expect(meets(z.guide!, chip)).toBe(false);
      expect(z.guide!.y).toBeGreaterThanOrEqual(0);
      expect(z.guide!.y + z.guide!.height).toBeLessThanOrEqual(600);
    }
  });

  it('a shifted guide that would lie over an edge band is not shifted there: every guide is hit where it is drawn', () => {
    // the chip leaves only a shift down, which would put the outer bottom guide on the bottom edge band
    const chip = R(240, 130, 380, 260);
    const { zones } = zonesOf({ kind: 'view', ref: 'files' }, {}, { avoid: [chip] });
    for (const z of contentGuides(zones)) {
      if (z.refused) continue;
      const g = z.guide!;
      expect(zones[hitZone(zones, g.x + g.width / 2, g.y + g.height / 2)]).toBe(z);
    }
  });
});
