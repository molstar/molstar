/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { drag, setAttr, setStyle, watch } from '../../../dom/index.js';
import { type ZoomModel, zoomModel } from '../zoom-model.js';
import { ZoomView } from '../zoom-view.js';

// A fake graph for the zoomable drawing's story and its tests (zoom §1): 200 nodes on a spiral, each joined to a node
// before it; a click on a node selects it; one node keeps its own drag (`data-msui-grab`) and its edges follow; labels
// at a fixed size, shown once the nodes are far enough apart for them.

/** The graph's nodes: the spiral's places, each one's parent (the first has none). */
export function fakeGraph(n = 200) {
  const nodes: { x: number; y: number; parent: number }[] = [];
  for (let i = 0; i < n; i++) {
    const a = i * 2.39996;
    const r = 12 * Math.sqrt(i);
    nodes.push({ x: Math.cos(a) * r, y: Math.sin(a) * r, parent: i ? Math.floor((i - 1) / 3) : -1 });
  }
  return nodes;
}

/** A node's radius and the label's size, in pixels on the screen. */
const Radius = 4;
const LabelPx = 11;
/** Labels show once neighbours are this far apart on the screen (pixels). */
const LabelRoom = 36;

/** The graph in a zoomable drawing, `width` by `height` px; the node `grab` keeps its own drag. */
export function GraphBench(props: { width?: number; height?: number; model?: ZoomModel; grab?: number } = {}) {
  const model = props.model ?? zoomModel();
  const nodes = fakeGraph();
  const grab = props.grab ?? 0;
  const selected = new State<number | undefined>(undefined);
  const grabAt = new State({ x: nodes[grab].x, y: nodes[grab].y });
  const span = nodes.reduce(
    (b, p) => ({
      x0: Math.min(b.x0, p.x),
      y0: Math.min(b.y0, p.y),
      x1: Math.max(b.x1, p.x),
      y1: Math.max(b.y1, p.y),
    }),
    { x0: Infinity, y0: Infinity, x1: -Infinity, y1: -Infinity },
  );
  const bounds = { x: span.x0, y: span.y0, width: span.x1 - span.x0, height: span.y1 - span.y0 };
  const place = (i: number) => (i === grab ? grabAt.value : nodes[i]);

  const edges = (
    <path fill="none" stroke="var(--msui-line-strong)" vector-effect="non-scaling-stroke" />
  ) as SVGElement;
  watch([grabAt], () => {
    let d = '';
    for (let i = 1; i < nodes.length; i++) {
      const a = place(i);
      const b = place(nodes[i].parent);
      d += `M${a.x} ${a.y}L${b.x} ${b.y}`;
    }
    setAttr(edges, 'd', d);
  });

  const circles = nodes.map((p, i) => {
    const c = (
      <circle
        data-node={String(i)}
        data-msui-grab={i === grab ? '' : undefined}
        cx={String(p.x)}
        cy={String(p.y)}
        fill={i === grab ? 'var(--msui-text)' : 'var(--msui-accent)'}
        stroke="var(--msui-bg)"
        vector-effect="non-scaling-stroke"
        style={i === grab ? 'cursor: grab' : 'cursor: pointer'}
        onClick={() => selected.set(selected.value === i ? undefined : i)}
      />
    ) as SVGCircleElement;
    return c;
  });
  const labels = nodes.map(
    (p, i) => (<text x={String(p.x)} y={String(p.y)} dx="0.8em" dy="0.35em">{`n${i}`}</text>) as SVGTextElement,
  );
  const labelLayer = (
    <g fill="var(--msui-text-muted)" font-family="var(--msui-font-sans)" style="pointer-events: none">
      {labels}
    </g>
  ) as SVGGElement;

  // fixed sizes on the screen: the radius and the labels' size by the scale; labels where they fit
  watch([model.scale], () => {
    const k = model.scale.value;
    for (const c of circles) setAttr(c, 'r', String(Radius / k));
    setAttr(labelLayer, 'font-size', String(LabelPx / k));
    setStyle(labelLayer, 'display', k * 12 >= LabelRoom ? null : 'none');
  });
  watch([selected], () => {
    circles.forEach((c, i) => {
      const on = selected.value === i;
      setAttr(c, 'stroke-width', on ? '3' : '1');
      setAttr(c, 'stroke', on ? 'var(--msui-focus)' : 'var(--msui-bg)');
      setAttr(c, 'data-selected', on);
    });
  });
  watch([grabAt], () => {
    const at = grabAt.value;
    setAttr(circles[grab], 'cx', String(at.x));
    setAttr(circles[grab], 'cy', String(at.y));
    setAttr(labels[grab], 'x', String(at.x));
    setAttr(labels[grab], 'y', String(at.y));
  });
  // the grabbed node's own drag: the pointer's move over the scale, in the drawing's units
  let last = { x: 0, y: 0 };
  drag(circles[grab], {
    start: (e) => {
      last = { x: e.clientX, y: e.clientY };
      return true;
    },
    move: (e) => {
      const k = model.transform.value.k;
      const at = grabAt.value;
      grabAt.set({ x: at.x + (e.clientX - last.x) / k, y: at.y + (e.clientY - last.y) / k });
      last = { x: e.clientX, y: e.clientY };
    },
  });

  return (
    <div
      style={`display: flex; width: ${props.width ?? 420}px; max-width: 100%; height: ${props.height ?? 360}px; border-radius: var(--msui-radius-lg); background: var(--msui-surface-sunken); box-shadow: inset 0 0 0 1px var(--msui-line);`}
    >
      <ZoomView bounds={bounds} model={model} labels={{ drawing: 'Graph' }}>
        <g>
          {edges}
          {circles}
          {labelLayer}
        </g>
      </ZoomView>
    </div>
  );
}
