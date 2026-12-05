/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Button } from '../../../../components/button/button.js';
import { Icon } from '../../../../components/icon/icon.js';
import { type Child, domView, onCleanup, Show } from '../../../../dom/index.js';
import { findView, type Rect } from '../../../../shell/layout.js';
import { ShellModel, type ShellViewDef } from '../../../../shell/shell-model.js';
import { ShellView } from '../../../../shell/shell-view.js';
import { DockingMock, type OverState } from './docking.js';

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

/** Notes and Outline in the right group (the rail's), Files and Properties in a group on the main area's left. */
export function arrangeStandIns(shell: ShellModel): void {
  shell.show('notes');
  shell.move('files', { kind: 'edge', of: 'main', side: 'left', size: 240 });
  const left = findView(shell.layout.value, 'files')?.group.id;
  if (left) shell.move('properties', { kind: 'group', id: left });
  shell.show('files');
}

const shapes: readonly { kind: 'circle' | 'rect' | 'triangle'; x: number; y: number; s: number; fill: string }[] = [
  { kind: 'circle', x: 22, y: 30, s: 9, fill: '#e07a5f' },
  { kind: 'rect', x: 58, y: 22, s: 14, fill: '#3d85c6' },
  { kind: 'triangle', x: 40, y: 64, s: 16, fill: '#81b29a' },
  { kind: 'circle', x: 76, y: 70, s: 6, fill: '#f2cc8f' },
  { kind: 'rect', x: 14, y: 72, s: 8, fill: '#9b72cf' },
];

/** The app's content: a canvas of shapes, and the view shown over it (the faked `over`). */
function Content(props: { over: ReadonlyState<OverState | undefined>; putBack(): void }) {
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
      <Show when={props.over}>
        {(o) => (
          <div
            data-mock-over=""
            role="group"
            aria-label={`${o.title}, over the content`}
            style="position: absolute; inset: 25%; display: grid; grid-template-rows: auto 1fr; background: var(--msui-surface-raised); color: var(--msui-text); border: 1px solid var(--msui-line); border-radius: var(--msui-radius-md); box-shadow: var(--msui-shadow-float);"
          >
            <div style="display: flex; align-items: center; gap: var(--msui-space-2); padding: var(--msui-space-1) var(--msui-space-2); border-bottom: 1px solid var(--msui-line);">
              <span style="flex: 1; font-weight: var(--msui-weight-strong);">{o.title}</span>
              <Button
                variant="ghost"
                size="xs"
                icon={<Icon name="x" />}
                title="Put it back"
                onClick={() => props.putBack()}
              />
            </div>
            <div style="padding: var(--msui-space-2); color: var(--msui-text-muted);">
              Over the content (faked: the shell has no such place yet).
            </div>
          </div>
        )}
      </Show>
    </div>
  );
}

const css = `
[data-docking-mock] { position: relative; }
[data-docking-mock] [role="tab"], [data-docking-mock] [data-rail-button], [data-docking-mock] [data-msui-view] > header { touch-action: none; }
[data-docking-mock][data-dock-dragging], [data-docking-mock][data-dock-dragging] * { user-select: none; cursor: grabbing; }
[data-dock-source] { opacity: 0.45; }
[data-dock-overlay] { position: fixed; inset: 0; pointer-events: none; z-index: 1000; }
[data-dock-overlay] [data-dock-band], [data-dock-overlay] [data-dock-mark], [data-dock-preview], [data-dock-ghost] { position: fixed; box-sizing: border-box; }
[data-dock-band] { background: color-mix(in srgb, var(--msui-text) 7%, transparent); }
[data-dock-mark] { border: 1.5px solid color-mix(in srgb, var(--msui-text) 60%, transparent); border-radius: var(--msui-radius-sm); background: color-mix(in srgb, var(--msui-surface) 70%, transparent); }
[data-dock-mark][data-on] { border-color: var(--msui-accent); background: color-mix(in srgb, var(--msui-accent) 35%, transparent); }
[data-dock-preview] { background: color-mix(in srgb, var(--msui-accent) 16%, transparent); border: 1px solid var(--msui-accent); border-radius: var(--msui-radius-md); transition: left 90ms, top 90ms, width 90ms, height 90ms; }
[data-dock-preview][data-caret] { background: var(--msui-accent); border: 0; border-radius: 1px; }
@media (prefers-reduced-motion: reduce) { [data-dock-preview] { transition: none; } }
[data-dock-ghost] { padding: 4px 10px; background: var(--msui-surface-raised); color: var(--msui-text); box-shadow: var(--msui-shadow-float); border-radius: var(--msui-radius-md); white-space: nowrap; }
[data-dock-live] { position: absolute; width: 1px; height: 1px; overflow: hidden; clip-path: inset(50%); }
[hidden][data-dock-overlay], [data-dock-preview][hidden], [data-dock-ghost][hidden] { display: none; }
`;

export interface DockingShellProps {
  /** Starts locked. */
  readonly locked?: boolean;
  /** Views marked as never entering the main area's region (the draft's `moves.region: false`). */
  readonly outOfRegion?: readonly string[];
  readonly width?: string;
  readonly height?: string;
  /** Given the mock and its shell once made (the twin drives them). */
  ready?(mock: DockingMock, shell: ShellModel): void;
  /** The measure the mock reads boxes with (the twin's fixed geometry). */
  measure?(el: Element): Rect;
}

/** The stand-in shell with the docking mock on it, a bar above: Undo, Locked, and the status of the last move. */
export function DockingShell(props: DockingShellProps): Child {
  const shell = new ShellModel({ mode: 'desktop' });
  shell.registerViews(standInViews());
  arrangeStandIns(shell);
  const locked = new State(!!props.locked);
  const status = new State('Drag a tab, a rail button or a group header.');
  const over = new State<OverState | undefined>(undefined);
  let mock: DockingMock | undefined;
  const box = (
    <div
      style={`display: flex; width: ${props.width ?? '760px'}; height: ${props.height ?? '440px'}; border: 1px solid var(--msui-line);`}
    >
      <ShellView shell={shell} main={() => <Content over={over} putBack={() => mock?.putBack()} />} />
    </div>
  ) as HTMLElement;
  const out = props.outOfRegion ?? [];
  const m = new DockingMock({
    shell,
    root: box,
    locked,
    over,
    mayEnterRegion: (ref) => !out.includes(ref),
    measure: props.measure,
    onStatus: (t) => status.set(t),
  });
  mock = m;
  onCleanup(() => m.dispose());
  props.ready?.(m, shell);
  return (
    <div style="display: grid; gap: var(--msui-space-2); justify-items: start;">
      <style>{css}</style>
      <div style="display: flex; align-items: center; gap: var(--msui-space-3);">
        <Button
          size="sm"
          icon={<Icon name="undo-2" />}
          disabled={derive(m.undoCount, (n) => n === 0)}
          title="Undo the last layout change (mod+alt+Z)"
          onClick={() => m.undo()}
        >
          Undo
        </Button>
        <label style="display: flex; align-items: center; gap: var(--msui-space-1);">
          <input
            type="checkbox"
            data-mock-lock=""
            checked={locked}
            onChange={(e: Event) => locked.set((e.currentTarget as HTMLInputElement).checked)}
          />
          Locked
        </label>
        <span data-mock-status="" style="color: var(--msui-text-muted);">
          {status}
        </span>
      </div>
      {box}
    </div>
  );
}
