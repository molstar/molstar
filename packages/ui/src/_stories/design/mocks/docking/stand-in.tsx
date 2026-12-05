/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { Button } from '../../../../components/button/button.js';
import { openMenuBelow } from '../../../../components/context-menu/context-menu.js';
import { Icon } from '../../../../components/icon/icon.js';
import { type Child, domView, For, onCleanup } from '../../../../dom/index.js';
import { allGroups, findView, type Rect, railGroup, type ShellLayout, setHidden } from '../../../../shell/layout.js';
import { ShellModel, type ShellViewDef } from '../../../../shell/shell-model.js';
import { ShellView } from '../../../../shell/shell-view.js';
import { DockingMock, type MockLayout } from './docking.js';

// The docking mock's stand-in app: four neutral views (Notes, Outline, Files, Properties) in two groups beside a main
// area that is a canvas of shapes. Fake data; nothing of any app's domain.

const rows = (items: readonly string[], icon: Parameters<typeof Icon>[0]['name']) => (
  <div class="msui-list">
    {items.map((t) => (
      <div class="msui-row">
        <span class="msui-slot">
          <Icon name={icon} />
        </span>
        <span>{t}</span>
      </div>
    ))}
  </div>
);

/** The stand-in views (each a list of fake rows). */
export function standInViews(): ShellViewDef[] {
  return [
    {
      id: 'notes',
      title: 'Notes',
      icon: 'scroll-text',
      render: domView(() => rows(['Monday: draft the outline', 'Tuesday: review', 'Ideas for later'], 'pencil')),
    },
    {
      id: 'outline',
      title: 'Outline',
      icon: 'list-tree',
      render: domView(() => rows(['Introduction', 'Part one', 'Part two', 'Summary'], 'list')),
    },
    {
      id: 'files',
      title: 'Files',
      icon: 'folder-open',
      render: domView(() => rows(['report.md', 'figures.svg', 'table.csv', 'notes.txt'], 'file')),
    },
    {
      id: 'properties',
      title: 'Properties',
      icon: 'sliders-horizontal',
      render: domView(() => rows(['Width: 640', 'Height: 480', 'Opacity: 0.8', 'Visible: yes'], 'tag')),
    },
  ];
}

/** A plot: a canvas-like view, the one that stands alone in the `StandsAlone` story (a few bars). */
export function plotView(): ShellViewDef {
  const bars = [42, 68, 30, 84, 56, 72, 38];
  return {
    id: 'plot',
    title: 'Plot',
    icon: 'chart-gantt',
    render: domView(() => (
      <svg viewBox="0 0 100 60" preserveAspectRatio="none" style="width: 100%; height: 100%; display: block;">
        {bars.map((h, i) => (
          <rect
            x={String(6 + i * 13)}
            y={String(56 - h * 0.6)}
            width="9"
            height={String(h * 0.6)}
            fill="var(--msui-accent)"
            opacity="0.7"
          />
        ))}
      </svg>
    )),
  };
}

/** Notes and Outline in the right group (the rail's), Files and Properties in a group on the main area's left. */
export function arrangeStandIns(shell: ShellModel): void {
  shell.show('notes');
  shell.move('files', { kind: 'split', node: 'main', side: 'left', size: 240 });
  const left = findView(shell.layout.value, 'files')?.group.id;
  if (left) shell.move('properties', { kind: 'tab', group: left });
  shell.show('files');
}

/**
 * The stand-in app's named layouts (shell D11), the first the default: Default (as arranged), Side by side (Files and
 * Properties beside the content on its left, Notes on its right, in the region; the rail's column folded), Focus
 * (every view hidden: the content alone, the rail kept). Each taken from the live shell, then the default put back.
 */
export function standInLayouts(shell: ShellModel): MockLayout[] {
  const base = shell.save();
  const take = (id: string, label: string, make: () => void): MockLayout => {
    shell.restore(base);
    make();
    const layout = shell.save();
    return { id, label, layout };
  };
  const layouts = [
    { id: 'default', label: 'Default', layout: base },
    take('side-by-side', 'Side by side', () => {
      // Files and Properties beside the content on its left, Notes on its right; the left column goes. Sizes given:
      // the region's panes are not clamped on `split` (a bug on master the slice fixes).
      shell.split('files', 'left', 'content', 180);
      const g = findView(shell.layout.value, 'files')?.group.id;
      if (g) shell.move('properties', { kind: 'tab', group: g });
      shell.split('notes', 'right', 'content', 180);
      // The rail's column folded to the rail: the content takes the room.
      const rail = railGroup(shell.layout.value);
      if (rail) shell.collapse(rail.id);
    }),
    take('focus', 'Focus', () => {
      let l: ShellLayout = shell.layout.value;
      for (const ref of allGroups(l).flatMap((g) => g.views)) l = setHidden(l, ref, true);
      shell.restore(l);
    }),
  ];
  shell.restore(base);
  return layouts;
}

const shapes: readonly { kind: 'circle' | 'rect' | 'triangle'; x: number; y: number; s: number; fill: string }[] = [
  { kind: 'circle', x: 22, y: 30, s: 9, fill: '#e07a5f' },
  { kind: 'rect', x: 58, y: 22, s: 14, fill: '#3d85c6' },
  { kind: 'triangle', x: 40, y: 64, s: 16, fill: '#81b29a' },
  { kind: 'circle', x: 76, y: 70, s: 6, fill: '#f2cc8f' },
  { kind: 'rect', x: 14, y: 72, s: 8, fill: '#9b72cf' },
];

/** The app's content: a canvas of shapes. */
function Content() {
  return (
    <div
      data-mock-content=""
      style="position: relative; width: 100%; height: 100%; overflow: hidden; background: var(--msui-surface-sunken);"
    >
      <svg viewBox="0 0 100 100" preserveAspectRatio="xMidYMid meet" style="width: 100%; height: 100%; display: block;">
        {shapes.map((p) =>
          p.kind === 'circle' ? (
            <circle cx={String(p.x)} cy={String(p.y)} r={String(p.s)} fill={p.fill} />
          ) : p.kind === 'rect' ? (
            <rect
              x={String(p.x - p.s / 2)}
              y={String(p.y - p.s / 2)}
              width={String(p.s)}
              height={String(p.s)}
              fill={p.fill}
            />
          ) : (
            <polygon
              points={`${p.x},${p.y - p.s / 2} ${p.x + p.s / 2},${p.y + p.s / 2} ${p.x - p.s / 2},${p.y + p.s / 2}`}
              fill={p.fill}
            />
          ),
        )}
      </svg>
    </div>
  );
}

const css = `
[data-docking-mock] { position: relative; }
[data-docking-mock] [role="tab"], [data-docking-mock] [data-rail-button], [data-docking-mock] [data-msui-view] > header { touch-action: none; }
[data-docking-mock][data-dock-dragging], [data-docking-mock][data-dock-dragging] * { user-select: none; cursor: grabbing; }
[data-dock-source] { opacity: 0.45; }
[data-dock-overlay] { position: fixed; inset: 0; pointer-events: none; z-index: 1000; }
[data-docking-mock][data-dock-refused], [data-docking-mock][data-dock-refused] * { cursor: no-drop; }
[data-dock-overlay] [data-dock-band], [data-dock-overlay] [data-dock-outline], [data-dock-overlay] [data-dock-guide], [data-dock-preview], [data-dock-label], [data-dock-ghost] { position: fixed; box-sizing: border-box; }
[data-dock-outline] { border: 1px dashed color-mix(in srgb, var(--msui-text) 40%, transparent); border-radius: var(--msui-radius-md); }
[data-dock-band] { display: none; }
[data-dock-guide] { display: grid; place-items: center; background: var(--msui-surface-raised); color: var(--msui-text); border: 1px solid var(--msui-line); border-radius: var(--msui-radius-sm); box-shadow: var(--msui-shadow-float); }
[data-dock-guide][data-on] { color: var(--msui-accent); border-color: var(--msui-accent); box-shadow: var(--msui-shadow-float), inset 0 0 0 1px var(--msui-accent); }
[data-dock-guide][data-refused] { opacity: 0.35; filter: grayscale(1); box-shadow: none; }
[data-dock-preview] { background: color-mix(in srgb, var(--msui-accent) 16%, transparent); border: 2px solid var(--msui-accent); border-radius: var(--msui-radius-md); transition: left var(--msui-motion-fast, 90ms), top var(--msui-motion-fast, 90ms), width var(--msui-motion-fast, 90ms), height var(--msui-motion-fast, 90ms); }
[data-dock-preview][data-caret] { background: var(--msui-accent); border: 0; border-radius: 1px; }
[data-dock-label][data-refused] { background: var(--msui-surface-raised); color: var(--msui-text-muted); border: 1px solid var(--msui-line); }
[data-dock-label] { transform: translateX(-50%); padding: 2px 8px; border-radius: 999px; background: var(--msui-accent); color: var(--msui-on-accent); font-size: var(--msui-text-xs); line-height: var(--msui-leading-xs); white-space: nowrap; transition: left var(--msui-motion-fast, 90ms), top var(--msui-motion-fast, 90ms); }
@media (prefers-reduced-motion: reduce) { [data-dock-preview], [data-dock-label] { transition: none; } }
[data-dock-ghost] { position: fixed; box-sizing: border-box; }
[data-dock-band] { background: color-mix(in srgb, var(--msui-text) 7%, transparent); }
[data-dock-mark] { border: 1.5px solid color-mix(in srgb, var(--msui-text) 60%, transparent); border-radius: var(--msui-radius-sm); background: color-mix(in srgb, var(--msui-surface) 70%, transparent); }
[data-dock-mark][data-on] { border-color: var(--msui-accent); background: color-mix(in srgb, var(--msui-accent) 35%, transparent); }
[data-dock-preview] { background: color-mix(in srgb, var(--msui-accent) 16%, transparent); border: 1px solid var(--msui-accent); border-radius: var(--msui-radius-md); transition: left 90ms, top 90ms, width 90ms, height 90ms; }
[data-dock-preview][data-caret] { background: var(--msui-accent); border: 0; border-radius: 1px; }
@media (prefers-reduced-motion: reduce) { [data-dock-preview] { transition: none; } }
[data-dock-ghost] { padding: 4px 10px; background: var(--msui-surface-raised); color: var(--msui-text); box-shadow: var(--msui-shadow-float); border-radius: var(--msui-radius-md); white-space: nowrap; }
[data-dock-live] { position: absolute; width: 1px; height: 1px; overflow: hidden; clip-path: inset(50%); }
[hidden][data-dock-overlay], [data-dock-preview][hidden], [data-dock-label][hidden], [data-dock-ghost][hidden] { display: none; }
`;

export interface DockingShellProps {
  /** Starts locked. */
  readonly locked?: boolean;
  /** Views marked as never entering the main area's region (the draft's `moves.region: false`). */
  readonly outOfRegion?: readonly string[];
  /** Adds the Plot view in a group of its own under the main area. */
  readonly plot?: boolean;
  /** Views that never share a group (the draft's `moves.join: false`). */
  readonly alone?: readonly string[];
  /** The views that move (the draft's default `moves: 'chosen'`); without it, every view (the drag's stories). */
  readonly movable?: readonly string[];
  readonly width?: string;
  readonly height?: string;
  /** Given the mock and its shell once made (the twin drives them). */
  ready?(mock: DockingMock, shell: ShellModel): void;
  /** The measure the mock reads boxes with (the twin's fixed geometry). */
  measure?(el: Element): Rect;
}

/** The stand-in shell with the docking mock on it, a bar above: Undo, Locked, Put back, and the status of the last move. */
export function DockingShell(props: DockingShellProps): Child {
  const shell = new ShellModel({ mode: 'desktop' });
  shell.registerViews(props.plot ? [...standInViews(), plotView()] : standInViews());
  arrangeStandIns(shell);
  if (props.plot) shell.move('plot', { kind: 'split', node: 'main', side: 'bottom', size: 140 });
  const locked = new State(!!props.locked);
  const status = new State('Drag a tab, a rail button or a group header.');
  const box = (
    <div
      style={`display: flex; width: ${props.width ?? '760px'}; height: ${props.height ?? '440px'}; border: 1px solid var(--msui-line);`}
    >
      {/* The stand-in app has no Home view: its mark, the shapes it shows, brings its rail back. */}
      <ShellView shell={shell} main={() => <Content />} railToggleIcon="shapes" />
    </div>
  ) as HTMLElement;
  const out = props.outOfRegion ?? [];
  const layouts = standInLayouts(shell);
  const m = new DockingMock({
    shell,
    root: box,
    locked,
    layouts,
    mayEnterRegion: (ref) => !out.includes(ref),
    standsAlone: (ref) => (props.alone ?? []).includes(ref),
    mayMove: props.movable ? (ref) => props.movable!.includes(ref) : undefined,
    measure: props.measure,
    onStatus: (t) => status.set(t),
  });
  onCleanup(() => m.dispose());
  props.ready?.(m, shell);
  return (
    <div style="display: grid; gap: var(--msui-space-2); justify-items: start;">
      <style>{css}</style>
      <div style="display: flex; flex-wrap: wrap; align-items: center; gap: var(--msui-space-3);">
        <Button
          size="sm"
          icon={<Icon name="undo-2" />}
          disabled={derive(m.undoCount, (n) => n === 0)}
          title="Undo the last layout change (mod+alt+Z)"
          onClick={() => m.undo()}
        >
          Undo
        </Button>
        <span data-mock-layouts="">
          <Button
            size="sm"
            icon={<Icon name="layout-grid" />}
            reason={derive(locked, (l) => (l ? 'The layout is locked' : undefined))}
            title="Named layouts and Reset layout"
            onClick={(e: MouseEvent) => {
              const anchor = e.currentTarget as HTMLElement;
              openMenuBelow(anchor.closest<HTMLElement>('.msui-root') ?? document.body, anchor, m.layoutItems());
            }}
          >
            Layout
          </Button>
        </span>
        <label style="display: flex; align-items: center; gap: var(--msui-space-1);">
          <input
            type="checkbox"
            data-mock-lock=""
            checked={locked}
            onChange={(e: Event) => locked.set((e.currentTarget as HTMLInputElement).checked)}
          />
          Locked
        </label>
        <span
          data-mock-put-back=""
          style="display: flex; align-items: center; gap: var(--msui-space-1);"
          hidden={derive(shell.hiddenViews, (h) => h.length === 0)}
        >
          Put back:
          <For each={shell.hiddenViews} by={(r) => r}>
            {(ref) => (
              <Button size="sm" icon={<Icon name="undo-2" />} onClick={() => m.putBack(ref)}>
                {shell.view(ref)?.title ?? ref}
              </Button>
            )}
          </For>
        </span>
        <span data-mock-status="" style="color: var(--msui-text-muted);">
          {status}
        </span>
      </div>
      {box}
    </div>
  );
}
