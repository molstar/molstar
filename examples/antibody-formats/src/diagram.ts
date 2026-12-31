/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { colorOf, Colors, type Format, isModelled, type Part, partsOf } from './formats.js';

const Size = { width: 24, height: 34 };
/** The three loops of a domain that binds: where each leaves its end, how far it reaches, how it leans. */
const Fingers = [
  { at: -6.6, reach: 3.2, lean: -24 },
  { at: 0, reach: 5.4, lean: 0 },
  { at: 6.6, reach: 3.2, lean: 24 },
];
let drawn = 0;

function svg(tag: string, attributes: Record<string, string | number>, ...children: (Node | string)[]) {
  const made = document.createElementNS('http://www.w3.org/2000/svg', tag);
  for (const [name, value] of Object.entries(attributes)) made.setAttribute(name, `${value}`);
  made.append(...children);
  return made;
}

/** A domain's name as it is written: V and C, the chain small and low after it. */
const nameOf = (kind: string) => [
  kind[0],
  svg('tspan', { dy: 1.6, 'font-size': '0.7em' }, kind.slice(1).replace(/\d/, '')),
  svg('tspan', { dy: -1.6 }, kind.replace(/\D/g, '')),
];

/**
 * A format as antibodies are drawn: a capsule a domain, a line where the chain goes on, three loops on the end of a
 * domain that binds. What the model lacks is an outline. Every format is drawn at one scale (`--unit`). With `on`, its domains can be pointed at and pressed.
 */
export function diagram(format: Format, on?: { point(part?: Part): void; press(part: Part): void }): SVGElement {
  const parts = partsOf(format);
  const xs = parts.map((p) => p.domain.at[0]);
  const ys = parts.map((p) => p.domain.at[1]);
  const [left, top] = [Math.min(...xs) - 20, Math.min(...ys) - 25];
  const [width, height] = [Math.max(...xs) + 20 - left, Math.max(...ys) + 20 - top];
  const box = [left, top, width, height].join(' ');
  const drawing = svg('svg', { viewBox: box, class: 'diagram', style: `--w: ${width}; --h: ${height}` });
  // one light from the upper left, over whatever color a domain has
  const light = `light-${++drawn}`;
  drawing.append(
    svg(
      'linearGradient',
      { id: light, x1: 0, y1: 0, x2: 1, y2: 1 },
      svg('stop', { offset: 0, 'stop-color': '#fff', 'stop-opacity': 0.42 }),
      svg('stop', { offset: 0.5, 'stop-color': '#fff', 'stop-opacity': 0 }),
      svg('stop', { offset: 1, 'stop-color': '#101a33', 'stop-opacity': 0.16 }),
    ),
  );
  if (!on) drawing.setAttribute('aria-hidden', 'true');

  for (const chain of format.chains)
    chain.domains.slice(1).forEach((domain, i) => {
      const [x, y] = chain.domains[i].at;
      const [x2, y2] = domain.at;
      // a linker between two domains side by side goes around under them
      const under = Math.abs(y2 - y) < 20 ? 34 : 0;
      drawing.append(
        svg('path', { d: `M${x} ${y}Q${(x + x2) / 2} ${(y + y2) / 2 + under} ${x2} ${y2}`, class: 'link' }),
      );
    });

  for (const part of parts) {
    const { domain } = part;
    const [x, y, turn] = domain.at;
    const seen = isModelled(part);
    const { width, height } = Size;
    const pill = { x: -width / 2, y: -height / 2, width, height, rx: 10.5 };
    const shape = svg('g', { transform: `translate(${x} ${y}) rotate(${turn})` });
    if (domain.of === 'trastuzumab')
      for (const { at, reach, lean } of Fingers)
        shape.append(
          svg('path', {
            d: `M-1.7 5V1C-3.4 ${-reach * 1.4} 3.4 ${-reach * 1.4} 1.7 1V5`,
            transform: `translate(${at} ${-height / 2}) rotate(${lean})`,
            class: 'loop',
            stroke: Colors.loops,
          }),
        );
    if (seen) shape.append(svg('rect', { ...pill, fill: colorOf(domain) }));
    shape.append(svg('rect', { ...pill, ...(seen ? { fill: `url(#${light})`, class: 'edge' } : { class: 'unseen' }) }));
    if (on) {
      const dark = !seen || !domain.of || domain.kind === 'VL';
      shape.append(
        svg('text', { y: 2.4, transform: `rotate(${-turn})`, class: dark ? 'dark' : '' }, ...nameOf(domain.kind)),
      );
      const name = `${domain.of ?? ''} ${domain.kind}`.trim();
      if (seen) {
        const said = {
          class: 'domain',
          role: 'button',
          tabindex: 0,
          'aria-label': name,
          'aria-pressed': false,
          'data-place': `${part.chain.id}:${domain.from}-${domain.to}`,
        };
        for (const [k, v] of Object.entries(said)) shape.setAttribute(k, `${v}`);
        shape.addEventListener('pointerenter', () => on.point(part));
        shape.addEventListener('pointerleave', () => on.point());
        shape.addEventListener('click', (e) => {
          e.stopPropagation();
          on.press(part);
        });
        shape.addEventListener('keydown', (e) => {
          const { key } = e as KeyboardEvent;
          if (key !== 'Enter' && key !== ' ') return;
          e.preventDefault();
          on.press(part);
        });
      }
      shape.append(svg('title', {}, seen ? name : `${name}: not in the model`));
    }
    drawing.append(shape);
  }
  return drawing;
}
