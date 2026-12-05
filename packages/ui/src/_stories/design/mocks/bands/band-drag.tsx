/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { on, Show } from '../../../../dom/index.js';
import { type BandsModel, type Edge, EdgeWords, Edges, type Rect } from './bands-model.js';

// A band by drag (docking draft L3's content compass, shell draft D10): a band's title, or a view's tab in the side
// panel, dragged over the content shows the compass: at each edge an inner guide (beside the content: a split) and
// an outer one (a band at that edge), Window at its centre, each with its pictogram and label. A drop on an outer guide
// lays the view as a band there; a refused edge's guide is greyed with its reason. The inner guides and Window are the
// docking mock's: here a drop on them only says what it would do.

/** A guide of the compass: `band` (outer), `beside` (inner, a split), or the centre's `window`. */
export type GuideKind = 'band' | 'beside' | 'window';

export interface Guide {
  readonly kind: GuideKind;
  readonly edge?: Edge;
  readonly label: string;
  /** Why it is refused (greyed, no preview, no drop). */
  readonly refused?: string;
}

interface Drag {
  readonly id: string;
  readonly x: number;
  readonly y: number;
  /** Past the threshold: the compass shows. */
  readonly on: boolean;
}

/** How far the pointer goes before a press becomes a drag (px). */
const Threshold = 4;
const GuideSize = 32;
/** The inner guides' offset from the centre, and the outer ones' (8 px apart, as the compass's cross). */
const Inner = GuideSize + 8;
const Outer = 2 * (GuideSize + 8);

const cap = (s: string) => s[0].toUpperCase() + s.slice(1);

export class BandDrag {
  readonly drag = new State<Drag | undefined>(undefined);
  /** The guide under the pointer. */
  readonly hot = new State<Guide | undefined>(undefined);
  /** The pointer, for the ghost. */
  readonly at = new State({ x: 0, y: 0 }, (a, b) => a.x === b.x && a.y === b.y);
  /** What the last drop did (the inner guides and Window only say it). */
  readonly said = new State('');

  constructor(readonly model: BandsModel) {}

  /** The compass's guides for the band being dragged. */
  guides(id: string): Guide[] {
    const out: Guide[] = [{ kind: 'window', label: 'Window' }];
    for (const e of Edges) {
      out.push({ kind: 'beside', edge: e, label: `Split at ${EdgeWords[e]}` });
      out.push({ kind: 'band', edge: e, label: `Band at ${EdgeWords[e]}`, refused: this.model.refusal(id, e) });
    }
    return out;
  }

  press(id: string, x: number, y: number): void {
    this.drag.set({ id, x, y, on: false });
  }

  move(x: number, y: number, guide: Guide | undefined): void {
    const d = this.drag.value;
    if (!d) return;
    if (!d.on && Math.hypot(x - d.x, y - d.y) < Threshold) return;
    if (!d.on) this.drag.set({ ...d, on: true });
    this.at.set({ x, y });
    this.hot.set(guide);
  }

  /** Released: a drop on an outer guide lays the band there. */
  release(guide: Guide | undefined): void {
    const d = this.drag.value;
    this.end();
    if (!d?.on || !guide) return;
    const title = this.model.band(d.id).title;
    if (guide.refused) this.said.set(`${title}: ${guide.refused}`);
    else if (guide.kind === 'band' && guide.edge) {
      this.model.move(d.id, guide.edge);
      this.said.set(`${title}: ${guide.label}`);
    } else this.said.set(`${title}: ${guide.label} (the docking mock's; nothing moved here)`);
  }

  end(): void {
    this.drag.set(undefined);
    this.hot.set(undefined);
  }
}

/** The guide an element is (`data-guide` on its button). */
function guideOf(drag: BandDrag, target: EventTarget | null): Guide | undefined {
  const el = (target as Element | null)?.closest?.<HTMLElement>('[data-guide]');
  const d = drag.drag.value;
  if (!el || !d) return undefined;
  const [kind, edge] = (el.dataset.guide ?? '').split(':') as [GuideKind, Edge | undefined];
  return drag.guides(d.id).find((g) => g.kind === kind && g.edge === edge);
}

/**
 * Wires the drag's pointer and keys under `root`: a press on a band's title or a side panel's tab, the moves and the
 * release on the document (not captured: the guide under the pointer is the event's target), Escape cancels.
 */
export function wireBandDrag(drag: BandDrag, root: HTMLElement): void {
  on<PointerEvent>(root, 'pointerdown', (e) => {
    if (e.button !== 0) return;
    const t = e.target as Element;
    const id =
      t.closest?.('[data-band-title]')?.closest<HTMLElement>('[data-band]')?.dataset.band ??
      t.closest?.<HTMLElement>('[data-tab]')?.dataset.tab;
    if (!id) return;
    e.preventDefault();
    drag.press(id, e.clientX, e.clientY);
  });
  const doc = root.ownerDocument;
  on<PointerEvent>(doc, 'pointermove', (e) => drag.move(e.clientX, e.clientY, guideOf(drag, e.target)));
  on<PointerEvent>(doc, 'pointerup', (e) => drag.release(guideOf(drag, e.target)));
  on<PointerEvent>(doc, 'pointercancel', () => drag.end());
  on<KeyboardEvent>(doc, 'keydown', (e) => {
    if (e.key === 'Escape' && drag.drag.value) drag.end();
  });
}

/** A guide's pictogram: the content's square, the result filled (a strip outside for a band, a half for a split). */
function Pictogram(props: { guide: Guide }) {
  const { kind, edge } = props.guide;
  const fill = 'currentColor';
  const box = <rect x="5" y="5" width="14" height="14" rx="1" fill="none" stroke="currentColor" stroke-width="1.5" />;
  let mark: Node | null = null;
  if (kind === 'window') mark = <rect x="8" y="8" width="8" height="8" rx="1" fill={fill} />;
  else if (kind === 'beside') {
    const r: Record<Edge, [number, number, number, number]> = {
      top: [5, 5, 14, 7],
      bottom: [5, 12, 14, 7],
      left: [5, 5, 7, 14],
      right: [12, 5, 7, 14],
    };
    const [x, y, w, h] = r[edge!];
    mark = <rect x={String(x)} y={String(y)} width={String(w)} height={String(h)} fill={fill} opacity="0.6" />;
  } else {
    // a band: a thin strip along that edge, over the content
    const r: Record<Edge, [number, number, number, number]> = {
      top: [5, 5, 14, 3],
      bottom: [5, 16, 14, 3],
      left: [5, 5, 3, 14],
      right: [16, 5, 3, 14],
    };
    const [x, y, w, h] = r[edge!];
    mark = <rect x={String(x)} y={String(y)} width={String(w)} height={String(h)} fill={fill} />;
  }
  return (
    <svg width="24" height="24" viewBox="0 0 24 24" aria-hidden="true">
      {box}
      {mark}
    </svg>
  );
}

/** Where a guide sits from the compass's centre. */
function offset(g: Guide): [number, number] {
  if (g.kind === 'window') return [0, 0];
  const d = g.kind === 'band' ? Outer : Inner;
  return g.edge === 'top' ? [0, -d] : g.edge === 'bottom' ? [0, d] : g.edge === 'left' ? [-d, 0] : [d, 0];
}

/** What a drop on `g` takes of the canvas's box (the preview). */
function preview(drag: BandDrag, g: Guide, box: Rect): Rect | undefined {
  const d = drag.drag.value;
  if (!d || g.refused || !g.edge)
    return g.kind === 'window'
      ? { x: box.x + box.width / 2 - 80, y: box.y + box.height / 2 - 60, width: 160, height: 120 }
      : undefined;
  const b = drag.model.band(d.id);
  const size =
    g.kind === 'band'
      ? drag.model.sizeOf({ ...b, edge: g.edge, folded: false }, drag.model.area.value)
      : 0.4 * (g.edge === 'top' || g.edge === 'bottom' ? box.height : box.width);
  const { x, y, width, height } = box;
  return g.edge === 'top'
    ? { x, y, width, height: size }
    : g.edge === 'bottom'
      ? { x, y: y + height - size, width, height: size }
      : g.edge === 'left'
        ? { x, y, width: size, height }
        : { x: x + width - size, y, width: size, height };
}

/** The compass over the content while a drag is on, its preview and label, and the ghost at the pointer. */
export function Compass(props: { drag: BandDrag; box: ReadonlyState<Rect> }) {
  const { drag } = props;
  const on = derive(drag.drag, (d) => (d?.on ? d.id : undefined));
  return (
    <Show when={on}>
      {(id) => {
        const guides = drag.guides(id);
        const centre = derive(props.box, (b) => ({ x: b.x + b.width / 2, y: b.y + b.height / 2 }));
        return (
          <div data-compass="" style="position: absolute; inset: 0; z-index: 5; pointer-events: none;">
            <Show when={derive([drag.hot, props.box], (g, b) => (g ? preview(drag, g, b) : undefined))}>
              {(r) => (
                <div
                  data-preview=""
                  style={`position: absolute; left: ${r.x}px; top: ${r.y}px; width: ${r.width}px; height: ${r.height}px; background: color-mix(in srgb, var(--msui-accent) 22%, transparent); outline: 2px solid var(--msui-accent); outline-offset: -2px;`}
                />
              )}
            </Show>
            {guides.map((g) => {
              const [dx, dy] = offset(g);
              const hot = derive(drag.hot, (h) => h?.kind === g.kind && h?.edge === g.edge);
              return (
                <button
                  type="button"
                  tabIndex={-1}
                  data-guide={g.edge ? `${g.kind}:${g.edge}` : g.kind}
                  data-refused={g.refused ? '' : undefined}
                  aria-label={g.refused ? `${g.label}: ${g.refused}` : g.label}
                  title={g.refused ? `${g.label}: ${g.refused}` : g.label}
                  style={derive([centre, hot], (c, h) =>
                    [
                      `position: absolute; left: ${c.x + dx - GuideSize / 2}px; top: ${c.y + dy - GuideSize / 2}px;`,
                      `width: ${GuideSize}px; height: ${GuideSize}px; padding: 0; display: grid; place-items: center;`,
                      'pointer-events: auto; border-radius: var(--msui-radius-md); border: 1px solid var(--msui-line);',
                      h && !g.refused
                        ? 'background: var(--msui-accent); color: var(--msui-accent-contrast, white);'
                        : 'background: var(--msui-surface-raised); color: var(--msui-text);',
                      g.refused ? 'opacity: 0.4; cursor: no-drop;' : 'cursor: copy;',
                      'box-shadow: 0 2px 6px rgb(0 0 0 / 0.18);',
                    ].join(' '),
                  )}
                >
                  <Pictogram guide={g} />
                </button>
              );
            })}
            <Show when={drag.hot}>
              {(g) => (
                <div
                  data-guide-label=""
                  style={derive(
                    centre,
                    (c) =>
                      `position: absolute; left: ${c.x}px; top: ${c.y + Outer + GuideSize / 2 + 8}px; transform: translateX(-50%); padding: 2px 8px; border-radius: var(--msui-radius-sm); background: var(--msui-surface-raised); color: var(--msui-text); font-size: var(--msui-text-xs); white-space: nowrap; box-shadow: 0 0 0 1px var(--msui-line);`,
                  )}
                >
                  {g.refused ? `${g.label}: ${g.refused}` : cap(g.label)}
                </div>
              )}
            </Show>
            <div
              data-ghost=""
              style={derive(
                drag.at,
                (p) =>
                  `position: fixed; left: ${p.x + 12}px; top: ${p.y + 12}px; padding: 2px 8px; border-radius: var(--msui-radius-sm); background: var(--msui-accent); color: var(--msui-accent-contrast, white); font-size: var(--msui-text-xs); opacity: 0.9;`,
              )}
            >
              {drag.model.band(id).title}
            </div>
          </div>
        );
      }}
    </Show>
  );
}
