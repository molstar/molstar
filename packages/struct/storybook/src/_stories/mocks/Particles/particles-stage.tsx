/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Particles mock's stand-in for the canvas: each list a cloud of dots in its cell (a sample of its particles, at
// most a few hundred), drawn by each visible representation (Spacefill dots, Orientation three short axes, Fibers
// polylines, Target a ring of sites per particle; a failed target's particles stay dots), the frame moving them, a pack
// a grid of tiles drawn where loaded. The stage's status line under it, with the frame chip (F-PART-4). Data colors
// are the themes' own; the rest is tokens.

import { colorToHex } from '@molstar/ui/components/color/color-picker';
import { watch } from '@molstar/ui/dom';
import { StatusChips, StatusLine } from '@molstar/ui/status/status-line';
import type { ListData, ParticlesMock, Repr } from './particles-model.js';
import { Dark2, RedWhiteBlue } from './particles-params.js';

const W = 480;
const H = 320;
const Sample = 220;

function random(seed: number) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

interface Dot {
  x: number;
  y: number;
  a: number;
  v: number;
  e: number;
}

/** A list's sample of particles in the picture: position, an angle, an attribute value, an entity. */
function dots(l: ListData, frame: number, count: number): Dot[] {
  const rnd = random(l.seed);
  const n = Math.min(
    Sample,
    Math.max(12, Math.round(Sample * Math.min(1, count / (l.frames?.[l.frames.length - 1] ?? count)))),
  );
  const out: Dot[] = [];
  for (let i = 0; i < n; i++) {
    const x = 40 + rnd() * (W - 80);
    const y = 30 + rnd() * (H - 60);
    const a = rnd() * Math.PI * 2;
    const drift = l.frames ? frame * 2.2 : 0;
    out.push({
      x: x + Math.cos(a) * drift,
      y: y + Math.sin(a) * drift,
      a: a + frame * 0.1,
      v: rnd(),
      e: Math.floor(rnd() * 6),
    });
  }
  return out;
}

function colorOf(r: Repr, d: Dot, i: number): string {
  switch (r.color.name) {
    case 'uniform':
      return colorToHex(r.color.params.value as number);
    case 'particle-attribute':
      return colorToHex(RedWhiteBlue[d.v < 0.33 ? 0 : d.v < 0.66 ? 1 : 2]);
    case 'particle-entity':
    case 'particle-hierarchy':
    case 'particle-compartment':
      return colorToHex([0x4e79a7, 0xf28e2b, 0x59a14f, 0xe15759, 0x76b7b2, 0xedc948][d.e]);
    default:
      return colorToHex(Dark2[i % Dark2.length]);
  }
}

function drawRepr(m: ParticlesMock, l: ListData, r: Repr, ds: readonly Dot[]): string {
  const out: string[] = [];
  const size = ((r.size.name === 'uniform' ? r.size.params.value : r.size.params.scale) as number) ?? 1;
  const alpha = r.alpha.toFixed(2);
  const failed = (m.targets.value[l.id] ?? []).some((t) => t.state !== 'ok');
  ds.forEach((d, i) => {
    const c = colorOf(r, d, i);
    if (r.type === 'spacefill' || (r.type === 'target' && failed)) {
      out.push(
        `<circle cx="${d.x.toFixed(1)}" cy="${d.y.toFixed(1)}" r="${(3 * size).toFixed(1)}" fill="${c}" fill-opacity="${alpha}"/>`,
      );
    } else if (r.type === 'target') {
      const rad = 6 * size;
      out.push(
        `<circle cx="${d.x.toFixed(1)}" cy="${d.y.toFixed(1)}" r="${rad.toFixed(1)}" fill="${c}" fill-opacity="${(0.35 * r.alpha).toFixed(2)}" stroke="${c}" stroke-opacity="${alpha}"/>`,
      );
      for (let k = 0; k < 3; k++) {
        const t = d.a + (k * Math.PI * 2) / 3;
        out.push(
          `<circle cx="${(d.x + Math.cos(t) * rad * 0.5).toFixed(1)}" cy="${(d.y + Math.sin(t) * rad * 0.5).toFixed(1)}" r="${(rad * 0.3).toFixed(1)}" fill="${c}" fill-opacity="${alpha}"/>`,
        );
      }
    } else if (r.type === 'orientation') {
      const len = Math.min(14, (r.params.axisLength as number) ?? 10);
      const axes: [string, number][] = [
        ['xColor', d.a],
        ['yColor', d.a + Math.PI / 2],
        ['zColor', d.a + Math.PI / 4],
      ];
      for (const [key, t] of axes) {
        const col = colorToHex((r.params[key] as number) ?? 0x808080);
        const k = key === 'zColor' ? 0.5 : 1;
        out.push(
          `<line x1="${d.x.toFixed(1)}" y1="${d.y.toFixed(1)}" x2="${(d.x + Math.cos(t) * len * k).toFixed(1)}" y2="${(d.y + Math.sin(t) * len * k).toFixed(1)}" stroke="${col}" stroke-opacity="${alpha}" stroke-width="1.5"/>`,
        );
      }
    }
  });
  if (r.type === 'fibers') {
    const rnd = random(l.seed + 1);
    for (let f = 0; f < Math.min(8, l.fibers); f++) {
      let x = 40 + rnd() * (W - 80);
      let y = 30 + rnd() * (H - 60);
      const pts = [`${x.toFixed(1)},${y.toFixed(1)}`];
      for (let k = 0; k < 8; k++) {
        x += (rnd() - 0.5) * 50;
        y += (rnd() - 0.5) * 50;
        pts.push(`${x.toFixed(1)},${y.toFixed(1)}`);
      }
      const c = colorOf(r, { x, y, a: 0, v: rnd(), e: f % 6 }, f);
      out.push(
        `<polyline points="${pts.join(' ')}" fill="none" stroke="${c}" stroke-opacity="${alpha}" stroke-width="${(3 * size).toFixed(1)}" stroke-linecap="round" stroke-linejoin="round"/>`,
      );
    }
  }
  return out.join('');
}

/** A pack: an 8 × 8 grid of its tiles, the ones in view outlined, the loaded ones drawn (coarse first). */
function drawTiles(m: ParticlesMock, l: ListData, r: Repr | undefined): string {
  const out: string[] = [];
  const t = m.tiles.value;
  const n = 8;
  const tw = (W - 80) / n;
  const th = (H - 60) / n;
  const start = (m.camera.value * 11) % 20;
  let k = 0;
  for (let j = 0; j < n; j++) {
    for (let i = 0; i < n; i++) {
      const idx = j * n + i;
      const inView = idx >= start && idx < start + Math.round((t.inView / 512) * 64 * 6);
      const x = 40 + i * tw;
      const y = 30 + j * th;
      out.push(
        `<rect x="${x.toFixed(1)}" y="${y.toFixed(1)}" width="${(tw - 2).toFixed(1)}" height="${(th - 2).toFixed(1)}" fill="none" stroke-width="1" style="stroke: var(--msui-line)" stroke-dasharray="${inView ? '0' : '2 3'}"/>`,
      );
      if (inView && r?.visible) {
        const loaded = k++ < Math.round((t.loaded / Math.max(1, t.inView)) * 24);
        const rnd = random(l.seed + idx);
        const count = loaded ? 9 : 3;
        for (let p = 0; p < count; p++) {
          const c = colorToHex([0x4e79a7, 0xf28e2b, 0x59a14f, 0xe15759][Math.floor(rnd() * 4)]);
          out.push(
            `<circle cx="${(x + 4 + rnd() * (tw - 10)).toFixed(1)}" cy="${(y + 4 + rnd() * (th - 10)).toFixed(1)}" r="${loaded ? 2.5 : 4}" fill="${c}" fill-opacity="${loaded ? 1 : 0.5}"/>`,
          );
        }
      }
    }
  }
  return out.join('');
}

function picture(m: ParticlesMock): string {
  const parts: string[] = [];
  for (const l of m.lists.value) {
    if (m.hidden.value.has(l.id) || l.state === 'reading') continue;
    const cell = m.cells.value[l.id];
    if (cell?.visible && l.cell) {
      parts.push(
        `<rect x="30" y="20" width="${W - 60}" height="${H - 40}" fill="none" stroke="${colorToHex(cell.color)}" stroke-opacity="${(cell.opacity / 100).toFixed(2)}" stroke-width="1.5"/>`,
      );
    }
    const reprs = m.reprs.value.filter((r) => r.list === l.id);
    if (l.tiled) {
      parts.push(drawTiles(m, l, reprs[0]));
      continue;
    }
    const frame = m.frames.get(l.id)?.index.value ?? 0;
    const ds = dots(l, frame, m.countOf(l, frame));
    for (const r of reprs) if (r.visible) parts.push(drawRepr(m, l, r, ds));
  }
  return `<svg viewBox="0 0 ${W} ${H}" width="100%" height="100%" preserveAspectRatio="xMidYMid meet" role="img" aria-label="The particles">${parts.join('')}</svg>`;
}

/** The canvas stand-in with the stage's status line (a finished action is a toast; the frame a chip). */
export function ParticlesStage(props: { mock: ParticlesMock }) {
  const { mock: m } = props;
  const host = (<div style="position: absolute; inset: 0;" />) as HTMLElement;
  const frames = [...m.frames.values()];
  watch([m.lists, m.reprs, m.hidden, m.cells, m.targets, m.tiles, m.camera, ...frames.map((f) => f.index)], () => {
    host.innerHTML = picture(m);
  });
  // The frame chip while the list's row is on screen (F-TRAJ-3's rule; the panel is always open here): a press picks it.
  watch(
    frames.map((f) => f.label),
    () => {
      m.status.setChips(
        frames.map((f) => ({
          id: `frames:${f.list}`,
          label: f.label.value,
          activate: () => void m.plugin.commands.run('scene.pick', { node: f.list }),
        })),
      );
    },
  );
  return (
    <div style="position: relative; flex: 1; min-width: 0; background: var(--msui-surface-sunken);" data-mock="stage">
      {host}
      <div style="position: absolute; left: var(--msui-space-3); bottom: var(--msui-space-3);" data-mock="status">
        <StatusLine status={m.status} />
      </div>
      <div style="position: absolute; right: var(--msui-space-3); bottom: var(--msui-space-3);" data-mock="chips">
        <StatusChips status={m.status} />
      </div>
    </div>
  );
}
