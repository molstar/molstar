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
import { Show } from '../../../../dom/index.js';
import { StageCompactWidth } from '../../../../stage/stage-model.js';
import { CanvasFocus, ShapesCanvas } from './canvas.js';
import { Controls, Readout } from './docking.js';
import { FreeOutline, isFolded, menuFrom, MockShell, type Rect, Rows, ShellFrame } from './frame.js';

// The ToolbarLine mock (the shell draft's D3): one line over the main area, following the free rectangle, its
// overflow by rule (`full` | `view-menu` | `one-menu`), measured by declared widths once a layout write or a resize.

export type Fit = 'full' | 'view-menu' | 'one-menu';

/** The draft's default (D3, Configuration). */
export const ViewMenuBelow = 800;
const Inset = 8;
const Gap = 8;
const Pad = 4;
const ButtonW = 28;
const ChipW = 132;
const MoreW = 28;
const ViewMenuW = 72;

interface Tool {
  readonly id: string;
  readonly label: string;
  readonly icon: IconName;
  readonly reason?: string;
}

const tools: readonly Tool[] = [
  { id: 'select', label: 'Select', icon: 'mouse-pointer-2' },
  { id: 'pen', label: 'Pen', icon: 'pencil' },
  { id: 'shape', label: 'Shape', icon: 'shapes' },
  { id: 'text', label: 'Text', icon: 'text-cursor-input', reason: 'Pick a shape to write on first' },
];

/** The options segment's fields with their declared widths (px). */
const fields: readonly { readonly id: string; readonly label: string; readonly width: number }[] = [
  { id: 'stroke', label: 'Stroke 2 px', width: 92 },
  { id: 'fill', label: 'Fill #f3a712', width: 100 },
  { id: 'size', label: 'Size 240 × 120', width: 116 },
  { id: 'opacity', label: 'Opacity 80 %', width: 104 },
  { id: 'corner', label: 'Corner 6 px', width: 92 },
];

const views: readonly { readonly id: string; readonly label: string; readonly icon: IconName }[] = [
  { id: 'grid', label: 'Grid', icon: 'layout-grid' },
  { id: 'snap', label: 'Snap', icon: 'crosshair' },
  { id: 'fit', label: 'Zoom to fit', icon: 'maximize' },
];

export interface LineLayout {
  readonly fit: Fit;
  /** The options fields on the line; the rest go under ⋯. */
  readonly shown: number;
}

const segment = (inner: number) => inner + 2 * Pad;

/** The rule (D3): view menu below `viewMenuBelow` of the free width, one menu while compact; the options shrink first. */
export function lineLayout(free: Rect, compact: boolean, chip: boolean, viewMenuBelow = ViewMenuBelow): LineLayout {
  if (compact) return { fit: 'one-menu', shown: 0 };
  const fit: Fit = free.width < viewMenuBelow ? 'view-menu' : 'full';
  const line = free.width - 2 * Inset;
  const fixed =
    (chip ? ChipW + Gap : 0) +
    segment(tools.length * ButtonW) +
    Gap +
    (fit === 'full' ? segment(views.length * ButtonW) : segment(ViewMenuW)) +
    Gap;
  const room = line - fixed - 2 * Pad;
  let used = 0;
  let shown = 0;
  for (const f of fields) {
    const more = shown + 1 < fields.length ? MoreW + 4 : 0;
    if (used + f.width + more > room) break;
    used += f.width + 4;
    shown++;
  }
  return { fit, shown };
}

const pill =
  'display: inline-flex; align-items: center; gap: 4px; height: 36px; padding: 0 4px; border-radius: 8px; background: var(--msui-surface-raised); box-shadow: inset 0 0 0 1px var(--msui-line), var(--msui-shadow-float); white-space: nowrap; flex: none; pointer-events: auto;';

/** The line, in the shell's coordinates: `--msui-stage-edge` in from the free rectangle's top, left and right. */
export function ToolbarLine(props: {
  free: ReadonlyState<Rect>;
  layout: ReadonlyState<LineLayout>;
  chip: ReadonlyState<boolean>;
}) {
  const tool = new State('select');
  const view = new State<Record<string, boolean>>({ grid: true, snap: false });
  const toolOf = (id: string) => tools.find((t) => t.id === id)!;
  const fieldRows = (from: number): ContextMenuItem[] =>
    fields.slice(from).map((f) => ({ id: f.id, label: f.label, run: () => {} }));
  const viewRows = (separated: boolean): ContextMenuItem[] =>
    views.map((v, i) => ({
      id: v.id,
      label: v.label,
      icon: v.icon,
      toggle: v.id !== 'fit',
      checked: view.value[v.id],
      separated: separated && i === 0,
      run: () => view.set({ ...view.value, [v.id]: !view.value[v.id] }),
    }));
  const chipView = () => (
    <Show when={props.chip}>
      {() => (
        <span data-line-chip="" style={`${pill} width: ${ChipW}px; padding: 0 4px 0 10px;`}>
          <span style="flex: 1;">Editing</span>
          <Button size="sm" variant="primary">
            Done
          </Button>
        </span>
      )}
    </Show>
  );
  return (
    <div
      class="mock-box"
      data-toolbar-line=""
      style={{
        position: 'absolute',
        left: derive(props.free, (f) => `${f.x + Inset}px`),
        top: derive(props.free, (f) => `${f.y + Inset}px`),
        width: derive(props.free, (f) => `${Math.max(0, f.width - 2 * Inset)}px`),
        height: '36px',
        display: 'flex',
        gap: `${Gap}px`,
        overflow: 'hidden',
      }}
    >
      <Show when={derive(props.layout, (l) => l.fit)}>
        {(fit) => {
          if (fit === 'one-menu') {
            return [
              chipView(),
              <span data-line-segment="one" style={pill}>
                <Button
                  size="sm"
                  variant="ghost"
                  icon={toolOf(tool.value).icon}
                  title="Tools and options"
                  onClick={(e) =>
                    menuFrom(e.currentTarget as Element, [
                      ...tools.map((t) => ({
                        id: t.id,
                        label: t.label,
                        icon: t.icon,
                        checked: tool.value === t.id,
                        disabled: t.reason,
                        run: () => tool.set(t.id),
                      })),
                      ...fieldRows(0).map((r, i) => ({ ...r, separated: i === 0 })),
                      ...viewRows(true),
                    ])
                  }
                >
                  <Icon name="chevron-down" />
                </Button>
              </span>,
            ];
          }
          return [
            chipView(),
            <span data-line-segment="tools" role="toolbar" aria-label="Tools" style={pill}>
              {tools.map((t) => (
                <Button
                  size="sm"
                  variant="ghost"
                  icon={t.icon}
                  title={t.label}
                  reason={t.reason}
                  pressed={derive(tool, (x) => x === t.id)}
                  onClick={() => tool.set(t.id)}
                />
              ))}
            </span>,
            <span data-line-segment="options" style={`${pill} flex: 1 1 auto; min-width: 0;`}>
              <Show when={props.layout}>
                {(l) => [
                  ...fields.slice(0, l.shown).map((f) => (
                    <span
                      data-field={f.id}
                      style={`display: inline-flex; align-items: center; width: ${f.width}px; height: 24px; padding: 0 6px; border-radius: 6px; background: var(--msui-surface-sunken); flex: none;`}
                    >
                      {f.label}
                    </span>
                  )),
                  l.shown < fields.length ? (
                    <Button
                      size="sm"
                      variant="ghost"
                      icon="ellipsis"
                      title={`${fields.length - l.shown} more options`}
                      onClick={(e) => menuFrom(e.currentTarget as Element, fieldRows(l.shown))}
                    />
                  ) : null,
                ]}
              </Show>
            </span>,
            <span data-line-segment="view" style={`${pill} margin-left: auto;`}>
              {fit === 'full' ? (
                views.map((v) => (
                  <Button
                    size="sm"
                    variant="ghost"
                    icon={v.icon}
                    title={v.label}
                    pressed={v.id === 'fit' ? undefined : derive(view, (s) => !!s[v.id])}
                    onClick={() => view.set({ ...view.value, [v.id]: !view.value[v.id] })}
                  />
                ))
              ) : (
                <Button
                  size="sm"
                  variant="ghost"
                  onClick={(e) => menuFrom(e.currentTarget as Element, viewRows(false))}
                >
                  View
                  <Icon name="chevron-down" />
                </Button>
              )}
            </span>,
          ];
        }}
      </Show>
    </div>
  );
}

/** The ToolbarLine mock's content, for the story and its twin. */
export function ToolbarLineMock(props: { shell?: MockShell }) {
  const shell =
    props.shell ??
    new MockShell({
      docking: 'over',
      rail: false,
      area: { width: 1120, height: 300 },
      sizes: { left: 220 },
      views: [
        { id: 'files', title: 'Files', icon: 'folder-open', body: () => <Rows rows={['notes.md', 'chart.csv']} /> },
      ],
      groups: [{ id: 'left', home: 'left', lower: false, views: ['files'], active: 'files' }],
    });
  const chip = new State(true);
  const compact = derive(shell.canvasBox, (b) => b.width < StageCompactWidth);
  const layout = derive(
    [shell.free, compact, chip],
    (f, c, ch) => lineLayout(f, c, ch),
    (a, b) => a.fit === b.fit && a.shown === b.shown,
  );
  return (
    <div style="display: grid; gap: 8px;">
      <Controls>
        <label style="display: inline-flex; align-items: center; gap: 6px;">
          Width
          <input
            type="range"
            min="440"
            max="1280"
            step="10"
            value={String(shell.area.value.width)}
            aria-label="Stage width"
            onInput={(e) => shell.setArea({ width: Number((e.currentTarget as HTMLInputElement).value), height: 300 })}
          />
        </label>
        <Button
          size="sm"
          pressed={derive(shell.layout, (l) => isFolded(l, l.groups[0]))}
          onClick={() => shell.toggleFold('left')}
        >
          Fold left
        </Button>
        <Button size="sm" pressed={chip} onClick={() => chip.set(!chip.value)}>
          Chip
        </Button>
      </Controls>
      <Controls>
        <Readout name="fit">{derive(layout, (l) => `fit ${l.fit}`)}</Readout>
        <Readout name="free">{derive(shell.free, (f) => `free width ${f.width}`)}</Readout>
        <Readout name="stage">{derive(shell.canvasBox, (b) => `stage width ${b.width}`)}</Readout>
        <Readout name="options">
          {derive(layout, (l) => (l.fit === 'one-menu' ? 'options in the menu' : `options on the line ${l.shown}`))}
        </Readout>
      </Controls>
      <div style="overflow-x: auto;">
        <ShellFrame
          shell={shell}
          canvas={<ShapesCanvas focus={new CanvasFocus()} focusOnPress={true} />}
          overlay={[<FreeOutline shell={shell} />, <ToolbarLine free={shell.free} layout={layout} chip={chip} />]}
        />
      </div>
    </div>
  );
}
