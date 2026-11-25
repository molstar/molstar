/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Sequence mock's fake 3D canvas: every residue a dot (a chain, a coil), a trajectory's frame moving them. It is
// the other end of the highlight: a pointer on a dot says hover through `hover.set` and the band lights it; what the
// band hovers lights the dots here (in 3D one highlight mark in one color: A3). Past the size gate it draws the chains
// as blobs and lights whole chains (EC-125). Drawn in data colors, as the engine would.

import { derive } from '@molstar/core/reactive';
import { watch } from '@molstar/ui/dom';
import { chainColor, dotPosition, HOVER, keyOf, SELECTED, type Spot, type StructureData } from './sequence-data.js';
import type { SequenceMock } from './sequence-model.js';

interface Dot {
  el: SVGElement;
  spot: Spot;
  color: string;
}

const svgNs = 'http://www.w3.org/2000/svg';

function circle(attrs: Record<string, string | number>): SVGElement {
  const el = document.createElementNS(svgNs, 'circle');
  for (const [k, v] of Object.entries(attrs)) el.setAttribute(k, String(v));
  return el;
}

/** The dots of one structure, residue by residue (a chain a coil), each with its handlers. */
function residueDots(mock: SequenceMock, s: StructureData, frame: number, frames: number, ghost = false): Dot[] {
  return s.chains.flatMap((chain, ci) =>
    Array.from(chain.seq, (_, i): Dot => {
      const [x, y] = dotPosition(s.id, ci, s.chains.length, i, chain.seq.length, frame, frames);
      const color = chainColor(ci);
      const el = circle({
        cx: x.toFixed(1),
        cy: y.toFixed(1),
        r: ghost ? 2.5 : 4.2,
        fill: color,
        opacity: ghost ? 0.3 : 0.9,
      });
      const spot: Spot = { structure: s.id, chain: chain.id, index: i };
      if (!ghost) {
        el.addEventListener('pointerenter', () => mock.hover(spot, 'canvas'));
        el.addEventListener('pointerleave', () => mock.hover(undefined, 'canvas'));
        el.addEventListener('click', (e) => mock.select(spot, (e as MouseEvent).shiftKey));
      }
      return { el, spot, color };
    }),
  );
}

/** The chains of the big structure as blobs: a ring of dots each, one hit target a chain (whole chains). */
function blobs(mock: SequenceMock, s: StructureData): Dot[] {
  const dots: Dot[] = [];
  const cols = 7;
  for (let k = 0; k < 42; k++) {
    const entity = k < 24 ? 0 : k < 32 ? 1 : k < 38 ? 2 : 3;
    const n = entity === 0 ? k : entity === 1 ? k - 23 : entity === 2 ? k - 31 : k - 37;
    const chain = `${entity}.${n + 1}`;
    const cx = 90 + (k % cols) * 70;
    const cy = 70 + Math.floor(k / cols) * 58;
    const spot: Spot = { structure: s.id, chain };
    for (let d = 0; d < 12; d++) {
      const a = (d / 12) * Math.PI * 2;
      const el = circle({
        cx: (cx + Math.cos(a) * 17).toFixed(1),
        cy: (cy + Math.sin(a) * 17).toFixed(1),
        r: 4.2,
        fill: chainColor(entity),
        opacity: 0.9,
      });
      dots.push({ el, spot, color: chainColor(entity) });
    }
    const hit = circle({ cx, cy, r: 24, fill: 'transparent' });
    hit.addEventListener('pointerenter', () => mock.hover(spot, 'canvas'));
    hit.addEventListener('pointerleave', () => mock.hover(undefined, 'canvas'));
    hit.addEventListener('click', (e) => mock.select(spot, (e as MouseEvent).shiftKey));
    dots.push({ el: hit, spot, color: 'transparent' });
  }
  return dots;
}

export function FakeCanvas(props: { mock: SequenceMock }) {
  const { mock } = props;
  const layer = document.createElementNS(svgNs, 'g');
  const ghosts = document.createElementNS(svgNs, 'g');
  let dots: Dot[] = [];
  const lit = derive([mock.hovered, mock.selectedKeys], (h, k) => ({ h, k }));
  const paint = () => {
    const { h, k } = lit.value;
    for (const d of dots) {
      if (d.color === 'transparent') continue;
      const hovered =
        !!h &&
        h.structure === d.spot.structure &&
        h.chain === d.spot.chain &&
        (h.index === undefined || h.index === d.spot.index);
      const picked = k.has(keyOf(d.spot)) || k.has(keyOf({ ...d.spot, index: undefined }));
      d.el.setAttribute('fill', hovered ? HOVER : picked ? SELECTED : d.color);
      d.el.setAttribute('r', hovered ? '6' : '4.2');
    }
  };
  // A frame moves every dot of the structure that plays; the document and the hover stay (F-SEQ-7, EC-114).
  const indexes = [...mock.trajectories.values()].map((t) => t.index);
  const drawn = new Map<string, number>();
  watch(indexes, () => {
    const frame = new Map([...mock.trajectories].map(([id, t]) => [id, t.index.value]));
    if (dots.length && [...frame].every(([id, i]) => drawn.get(id) === i)) return;
    for (const [id, i] of frame) drawn.set(id, i);
    dots = mock.structures.flatMap((s) =>
      s.big
        ? blobs(mock, s)
        : residueDots(mock, s, frame.get(s.id) ?? 0, mock.trajectories.get(s.id)?.count.value ?? 1),
    );
    layer.replaceChildren(...dots.map((d) => d.el));
    paint();
  });
  watch([lit], paint);
  // The models of an ensemble shown at once (EC-349): the other frames as faint copies behind the first.
  watch([mock.allModels], () => {
    ghosts.replaceChildren();
    for (const s of mock.structures) {
      if (!mock.allModels.value.has(s.id) || !s.frames) continue;
      for (let f = 1; f < s.frames; f++) {
        ghosts.append(...residueDots(mock, s, f, s.frames, true).map((d) => d.el));
      }
    }
  });
  return (
    <svg
      viewBox="0 0 600 400"
      preserveAspectRatio="xMidYMid meet"
      style="position: absolute; inset: 0; width: 100%; height: 100%;"
      data-mock="canvas"
    >
      {ghosts}
      {layer}
    </svg>
  );
}
