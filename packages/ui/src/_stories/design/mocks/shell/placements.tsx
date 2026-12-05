/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Button } from '../../../../components/button/button.js';
import type { ContextMenuItem } from '../../../../components/context-menu/context-menu.js';
import { Icon, type IconName } from '../../../../components/icon/icon.js';
import { on, onCleanup } from '../../../../dom/index.js';
import { CanvasFocus, ShapesCanvas } from './canvas.js';
import { Controls, Readout, rectText } from './docking.js';
import { FreeOutline, menuFrom, MockShell, type Rect, Rows, ShellFrame } from './frame.js';

// The Placements mock (the shell draft's D4): a view placed on the stage replace, beside on a side, over, off; one
// operation `place`, refusals with the app's reason, at most one `over` and one `replace`, Escape removes `over`, the
// motion by what changes (cut, fade, slide).

export type Placement = 'replace' | 'beside' | 'over' | 'off';
export type Side = 'right' | 'left' | 'bottom' | 'top';
export type Motion = 'cut' | 'fade' | 'slide' | 'none';

export interface Placed {
  readonly placement: Placement;
  readonly side: Side;
}

export interface PlacedViewDef {
  readonly id: string;
  readonly title: string;
  readonly icon: IconName;
  readonly sides?: readonly Side[];
  readonly refuse?: Partial<Record<Placement, string>>;
}

export type PlaceResult =
  | { readonly ok: true; readonly changed: boolean }
  | { readonly ok: false; readonly reason: string };

/** The draft's defaults: beside takes 40 % of the region, over is inset 8 px, the content dimmed to 60 %. */
export const BesideShare = 0.4;
export const OverInset = 8;
export const OverDim = 0.6;

/** The motion between two placements (D4, styles §7.1): to or from off a cut, into or out of over a fade, else a slide. */
export function motionOf(from: Placement, to: Placement, reduced: boolean): Motion {
  if (from === to) return 'none';
  if (from === 'off' || to === 'off') return 'cut';
  if (from === 'over' || to === 'over') return 'fade';
  return reduced ? 'fade' : 'slide';
}

/** The placements of a region's views over the shell's free rectangle. */
export class Placements {
  readonly placed = new State<Record<string, Placed>>({});
  readonly motion = new State<{ readonly ref: string; readonly motion: Motion }>({ ref: '', motion: 'none' });
  private readonly last: Record<string, Placed> = {};

  constructor(
    readonly views: readonly PlacedViewDef[],
    private readonly reduced: () => boolean = () => false,
  ) {}

  of(ref: string): Placed {
    return this.placed.value[ref] ?? { placement: 'off', side: this.def(ref).sides?.[0] ?? 'right' };
  }

  def(ref: string): PlacedViewDef {
    return this.views.find((v) => v.id === ref)!;
  }

  /** The last placement that was not off (a toggle brings it back). */
  lastOf(ref: string): Placed {
    return this.last[ref] ?? { placement: 'beside', side: this.def(ref).sides?.[0] ?? 'right' };
  }

  refusal(ref: string, placement: Placement, side?: Side): string | undefined {
    const def = this.def(ref);
    const r = def.refuse?.[placement];
    if (r) return r;
    if (placement === 'beside' && side && def.sides && !def.sides.includes(side))
      return `${def.title} does not sit at the ${side}`;
    return undefined;
  }

  place(ref: string, placement: Placement, side?: Side): PlaceResult {
    const reason = this.refusal(ref, placement, side);
    if (reason) return { ok: false, reason };
    const before = this.of(ref);
    const next: Placed = { placement, side: side ?? before.side };
    if (before.placement === next.placement && before.side === next.side) return { ok: true, changed: false };
    const all = { ...this.placed.value };
    // At most one over and one replace: a new one ends the one before.
    if (placement === 'over' || placement === 'replace') {
      for (const [other, p] of Object.entries(all)) {
        if (other !== ref && p.placement === placement) all[other] = { ...p, placement: 'off' };
      }
    }
    all[ref] = next;
    if (placement !== 'off') this.last[ref] = next;
    let motion = motionOf(before.placement, placement, this.reduced());
    if (motion === 'none' && before.side !== next.side) motion = this.reduced() ? 'fade' : 'slide';
    this.placed.set(all);
    this.motion.set({ ref, motion });
    return { ok: true, changed: true };
  }

  /** Escape: removes the view over the content (one rung). */
  escape(): boolean {
    const over = Object.entries(this.placed.value).find(([, p]) => p.placement === 'over');
    if (!over) return false;
    this.place(over[0], 'off');
    return true;
  }

  /** The content's share of the free rectangle: free minus what is placed beside it. */
  contentRect(free: Rect): Rect {
    const beside = Object.values(this.placed.value).find((p) => p.placement === 'beside');
    if (!beside) return free;
    return this.split(free, beside.side).content;
  }

  /** Where a view in this placement sits, in the shell's coordinates. */
  rectOf(ref: string, free: Rect): Rect | undefined {
    const p = this.of(ref);
    if (p.placement === 'off') return undefined;
    if (p.placement === 'replace') return free;
    if (p.placement === 'beside') return this.split(free, p.side).view;
    const c = this.contentRect(free);
    return { x: c.x + OverInset, y: c.y + OverInset, width: c.width - 2 * OverInset, height: c.height - 2 * OverInset };
  }

  private split(f: Rect, side: Side): { view: Rect; content: Rect } {
    const w = Math.round(f.width * BesideShare);
    const h = Math.round(f.height * BesideShare);
    switch (side) {
      case 'right':
        return { view: { ...f, x: f.x + f.width - w, width: w }, content: { ...f, width: f.width - w } };
      case 'left':
        return { view: { ...f, width: w }, content: { ...f, x: f.x + w, width: f.width - w } };
      case 'bottom':
        return { view: { ...f, y: f.y + f.height - h, height: h }, content: { ...f, height: f.height - h } };
      case 'top':
        return { view: { ...f, height: h }, content: { ...f, y: f.y + h, height: f.height - h } };
    }
  }
}

const placementRows: readonly {
  readonly id: string;
  readonly label: string;
  readonly placement: Placement;
  readonly side?: Side;
}[] = [
  { id: 'replace', label: 'Replace the content', placement: 'replace' },
  { id: 'beside-right', label: 'Beside, right', placement: 'beside', side: 'right' },
  { id: 'beside-left', label: 'Beside, left', placement: 'beside', side: 'left' },
  { id: 'beside-bottom', label: 'Beside, bottom', placement: 'beside', side: 'bottom' },
  { id: 'beside-top', label: 'Beside, top', placement: 'beside', side: 'top' },
  { id: 'over', label: 'Over the content', placement: 'over' },
  { id: 'off', label: 'Off', placement: 'off' },
];

/** A view's item in the toolbar's view segment (`placementItem`): a press toggles it, its menu offers the placements. */
function PlacementItem(props: { placements: Placements; view: string }) {
  const { placements } = props;
  const def = placements.def(props.view);
  const items = (): ContextMenuItem[] => {
    const now = placements.of(props.view);
    return placementRows.map((r) => ({
      id: r.id,
      label: r.label,
      checked: now.placement === r.placement && (r.placement !== 'beside' || now.side === r.side),
      disabled: placements.refusal(props.view, r.placement, r.side),
      separated: r.id === 'off',
      run: () => placements.place(props.view, r.placement, r.side),
    }));
  };
  return (
    <span style="display: inline-flex; gap: 0;">
      <Button
        size="sm"
        icon={def.icon}
        pressed={derive(placements.placed, (p) => (p[props.view]?.placement ?? 'off') !== 'off')}
        onClick={() => {
          const now = placements.of(props.view);
          const back = placements.lastOf(props.view);
          placements.place(props.view, now.placement === 'off' ? back.placement : 'off', back.side);
        }}
      >
        {def.title}
      </Button>
      <Button
        size="sm"
        variant="ghost"
        icon="chevron-down"
        title={`Place ${def.title}`}
        onClick={(e) => menuFrom(e.currentTarget as Element, items())}
      />
    </span>
  );
}

/** A bar chart stand-in. */
function ChartBody() {
  const bars = [0.4, 0.7, 0.55, 0.9, 0.3, 0.65];
  return (
    <svg viewBox="0 0 120 60" preserveAspectRatio="none" style="width: 100%; height: 100%;" aria-hidden="true">
      {bars.map((b, i) => (
        <rect
          x={6 + i * 19}
          y={60 - b * 56}
          width={13}
          height={b * 56}
          fill="var(--msui-accent)"
          opacity={0.5 + b / 2}
        />
      ))}
    </svg>
  );
}

const transitionFor = (m: Motion) =>
  m === 'slide' ? 'left 200ms ease, top 200ms ease, width 200ms ease, height 200ms ease' : 'none';

/** A placed view's box: always mounted, shown while placed, moved by its placement (slid, faded or cut). */
function PlacedView(props: { placements: Placements; view: string; free: ReadonlyState<Rect> }) {
  const { placements } = props;
  const def = placements.def(props.view);
  const rect = derive([placements.placed, props.free], (_, f) => placements.rectOf(props.view, f));
  const motion = derive(placements.motion, (m) => (m.ref === props.view ? m.motion : 'none'));
  const r = (fn: (x: Rect) => number) => derive(rect, (x) => (x ? `${fn(x)}px` : '0px'));
  return (
    <section
      data-placed={props.view}
      data-placement={derive(placements.placed, () => placements.of(props.view).placement)}
      data-motion={motion}
      aria-label={def.title}
      ref={(el: HTMLElement) => {
        // A fade plays on the box (styles §7.1's base duration); a cut and a slide are the styles' (no transition, or
        // the box's own on its edges).
        const sub = placements.motion.subscribe((m) => {
          if (m.ref === props.view && m.motion === 'fade' && typeof el.animate === 'function')
            el.animate([{ opacity: 0 }, { opacity: 1 }], { duration: 200, easing: 'ease' });
        });
        onCleanup(() => sub.unsubscribe());
      }}
      style={{
        position: 'absolute',
        left: r((x) => x.x),
        top: r((x) => x.y),
        width: r((x) => x.width),
        height: r((x) => x.height),
        display: derive(rect, (x) => (x ? 'flex' : 'none')),
        flexDirection: 'column',
        transition: derive(motion, transitionFor),
        background: 'var(--msui-surface)',
        color: 'var(--msui-text)',
        boxShadow: 'inset 0 0 0 1px var(--msui-line), var(--msui-shadow-float)',
        borderRadius: derive(placements.placed, () => (placements.of(props.view).placement === 'over' ? '8px' : '0')),
        pointerEvents: 'auto',
        zIndex: '1',
      }}
    >
      <div style="display: flex; align-items: center; gap: 6px; height: 32px; padding: 0 4px 0 8px; border-bottom: 1px solid var(--msui-line); flex: none;">
        <Icon name={def.icon} />
        <span style="flex: 1;">{def.title}</span>
        <Readout>{derive(placements.placed, () => placements.of(props.view).placement)}</Readout>
        <Button
          size="sm"
          variant="ghost"
          icon="x"
          title={`${def.title} off`}
          onClick={() => placements.place(props.view, 'off')}
        />
      </div>
      <div style="flex: 1; min-height: 0; padding: 8px;">
        {props.view === 'chart' ? (
          <ChartBody />
        ) : (
          <Rows icon="tag" rows={['Width 240', 'Height 120', 'Fill #f3a712']} />
        )}
      </div>
    </section>
  );
}

export const placedViews: readonly PlacedViewDef[] = [
  { id: 'chart', title: 'Chart', icon: 'chart-gantt', sides: ['right', 'left', 'bottom', 'top'] },
  {
    id: 'properties',
    title: 'Properties',
    icon: 'sliders-horizontal',
    refuse: { beside: 'Properties is too wide to sit beside the content' },
  },
];

/** The Placements mock's content, for the story and its twin. */
export function PlacementsMock(props: { shell?: MockShell; placements?: Placements }) {
  const shell =
    props.shell ??
    new MockShell({
      docking: 'over',
      rail: false,
      area: { width: 760, height: 380 },
      sizes: { left: 180 },
      views: [
        { id: 'files', title: 'Files', icon: 'folder-open', body: () => <Rows rows={['notes.md', 'chart.csv']} /> },
      ],
      groups: [{ id: 'left', home: 'left', lower: false, views: ['files'], active: 'files' }],
    });
  const reduced = () => typeof matchMedia === 'function' && !!matchMedia('(prefers-reduced-motion: reduce)')?.matches;
  const placements = props.placements ?? new Placements(placedViews, reduced);
  const content = derive([placements.placed, shell.free], (_, f) => placements.contentRect(f));
  const dim = derive(placements.placed, (p) => (Object.values(p).some((x) => x.placement === 'over') ? OverDim : 1));
  const paused = derive(placements.placed, (p) => Object.values(p).some((x) => x.placement === 'replace'));
  return (
    <div
      style="display: grid; gap: 8px;"
      ref={(el: HTMLElement) => {
        on(el, 'keydown', (e: KeyboardEvent) => {
          if (e.key === 'Escape' && placements.escape()) e.preventDefault();
        });
      }}
    >
      <Controls>
        {placements.views.map((v) => (
          <PlacementItem placements={placements} view={v.id} />
        ))}
        <Readout name="motion">{derive(placements.motion, (m) => `motion ${m.motion}`)}</Readout>
        <Readout name="content">{derive(content, (c) => `content ${rectText(c)}`)}</Readout>
      </Controls>
      <ShellFrame
        shell={shell}
        canvas={<ShapesCanvas focus={new CanvasFocus()} focusOnPress={true} dim={dim} paused={paused} />}
        overlay={[
          <FreeOutline shell={shell} />,
          ...placements.views.map((v) => <PlacedView placements={placements} view={v.id} free={shell.free} />),
        ]}
      />
    </div>
  );
}
