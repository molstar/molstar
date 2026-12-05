/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import {
  type ContextMenuItem,
  openContextMenu,
  openMenuBelow,
} from '../../../../components/context-menu/context-menu.js';
import { Segmented } from '../../../../components/segmented/segmented.js';
import { type Child, For, observeResize } from '../../../../dom/index.js';
import { Stage } from '../../../../stage/stage.js';
import { StageModel } from '../../../../stage/stage-model.js';
import { ColourBarContent, ScaleContent, TrackContent } from './band-content.js';
import { type BandsModel, Edges, type Rect, across } from './bands-model.js';
import { ShapesCanvas } from './canvas.js';

// The demo: a fake shell (a side panel of views not placed, the main area) around a `Stage` of shapes, and the bands
// the model lays along the content's edges. The shell's part is faked here (the band layer beside the stage, its
// menus); the stage is the package's.

const sameIds = (a: readonly string[], b: readonly string[]) => a.length === b.length && a.every((x, i) => x === b[i]);
export const rectStyle = (r: Rect) => `left: ${r.x}px; top: ${r.y}px; width: ${r.width}px; height: ${r.height}px;`;

export const Canvases = { light: '#f4f3ee', dark: '#17191f' } as const;

export interface BandsDemoProps {
  model: BandsModel;
  /** The stage (one is made: a light canvas). */
  stage?: StageModel;
  /** The Track's rows (a state the story's button adds to). */
  rows?: State<number>;
  /** More controls in the strip above the demo. */
  controls?: Child;
  width?: number;
  height?: number;
}

/** What the demo shares with its parts. */
interface Ctx {
  readonly model: BandsModel;
  readonly stage: StageModel;
  readonly rows: State<number>;
  readonly menuRoot: () => HTMLElement;
}

export function BandsDemo(props: BandsDemoProps) {
  const { model } = props;
  const stage = props.stage ?? new StageModel({ background: Canvases.light, empty: false, mark: false });
  const rows = props.rows ?? new State(2);
  const ids = derive(model.bands, (bs) => bs.filter((b) => b.where === 'band').map((b) => b.id), sameIds);
  const off = derive(model.bands, (bs) => bs.filter((b) => b.where === 'off').map((b) => b.id), sameIds);
  const ctx: Ctx = { model, stage, rows, menuRoot: () => main };

  const main = (
    <div
      data-main=""
      data-msui-shell-main=""
      style="position: relative; flex: 1 1 auto; min-width: 0; overflow: hidden; background: var(--msui-stage-color);"
    >
      <div data-stage-box="" style={derive(model.layout, (l) => `position: absolute; ${rectStyle(l.box)}`)}>
        <Stage model={stage} canvas={<ShapesCanvas stage={stage} />} />
      </div>
      <For each={ids} by={(id) => id}>
        {(id) => <BandView ctx={ctx} id={id} />}
      </For>
    </div>
  ) as HTMLElement;
  observeResize(main, (entries) => {
    const r = entries[entries.length - 1]?.contentRect;
    if (r) model.setArea(r.width, r.height);
  });

  const canvas = new State<'light' | 'dark'>(stage.background.value === Canvases.dark ? 'dark' : 'light');
  return (
    <div data-bands-demo="" style="display: grid; gap: var(--msui-space-2);">
      <div style="display: flex; flex-wrap: wrap; gap: var(--msui-space-3); align-items: center;">
        <Segmented
          label="Canvas"
          options={[
            { value: 'light', label: 'Light' },
            { value: 'dark', label: 'Dark' },
          ]}
          value={canvas}
          onChange={(v) => stage.setBackground(Canvases[v as 'light' | 'dark'])}
        />
        {props.controls}
      </div>
      <div
        style={{
          display: 'flex',
          width: `${props.width ?? 680}px`,
          maxWidth: '100%',
          height: `${props.height ?? 400}px`,
          border: '1px solid var(--msui-line)',
          borderRadius: 'var(--msui-radius-md)',
          overflow: 'hidden',
        }}
      >
        <SidePanel ctx={ctx} off={off} />
        {main}
      </div>
    </div>
  );
}

/** The fake side panel: the views that are off the content (removed, or not placed yet), each put back by a press. */
function SidePanel(props: { ctx: Ctx; off: ReadonlyState<readonly string[]> }) {
  const { model } = props.ctx;
  return (
    <div
      data-side-panel=""
      style="flex: 0 0 112px; display: flex; flex-direction: column; gap: var(--msui-space-1); padding: var(--msui-space-2); background: var(--msui-surface); border-right: 1px solid var(--msui-line); font-size: var(--msui-text-xs);"
    >
      <div style="color: var(--msui-text-muted);">Views</div>
      <For each={props.off} by={(id) => id}>
        {(id) => (
          <div style="display: grid; gap: 2px;">
            <div
              data-tab={id}
              style="padding: 2px 6px; border-radius: var(--msui-radius-sm); background: var(--msui-surface-raised); box-shadow: inset 0 0 0 1px var(--msui-line);"
            >
              {model.band(id).title}
            </div>
            <button type="button" data-put-back={id} onClick={() => model.putBack(id)}>
              Put back
            </button>
          </div>
        )}
      </For>
    </div>
  );
}

/** The band's menu (D10): Move to another edge (a refused edge greyed with its reason), Nearer the edge, Remove. */
export function bandMenu(ctx: Ctx, id: string): ContextMenuItem[] {
  const { model } = ctx;
  const b = model.band(id);
  const stack = model.at(b.edge);
  const items: ContextMenuItem[] = [
    {
      id: 'move',
      label: 'Move to',
      run() {},
      items: Edges.map((e) => ({
        id: `move-${e}`,
        label: e[0].toUpperCase() + e.slice(1),
        checked: e === b.edge,
        disabled: model.refusal(id, e),
        run: () => model.move(id, e),
      })),
    },
  ];
  if (stack.length > 1 && stack[0].id !== id)
    items.push({ id: 'nearer', label: 'Nearer the edge', run: () => model.nearer(id) });
  items.push({ id: 'remove', label: 'Remove', separated: true, run: () => model.remove(id) });
  return items;
}

/** One band: its content on the canvas's colour, in the canvas's ink, and its end (title and menu). */
function BandView(props: { ctx: Ctx; id: string }) {
  const { ctx, id } = props;
  const { model, stage } = ctx;
  const data = derive(model.bands, (bs) => bs.find((b) => b.id === id) ?? model.band(id));
  const edge = derive(data, (d) => d.edge);
  const box = derive(model.layout, (l) => l.bands[id]);
  const title = model.band(id).title;

  const content =
    id === 'track' ? (
      <TrackContent rows={ctx.rows} />
    ) : id === 'scale' ? (
      <ScaleContent edge={edge} />
    ) : (
      <ColourBarContent />
    );

  const menuButton = (
    <button
      type="button"
      data-band-menu=""
      aria-haspopup="menu"
      aria-label={`${title} menu`}
      style="border: 0; background: transparent; color: inherit; cursor: pointer; padding: 0 4px; font: inherit;"
      onClick={() => openMenuBelow(ctx.menuRoot(), menuButton, bandMenu(ctx, id))}
    >
      ⋯
    </button>
  ) as HTMLElement;

  return (
    <div
      data-band={id}
      data-edge={edge}
      data-msui-theme={derive(stage.ink, (i) => i.theme)}
      style={derive(box, (b) => (b ? `position: absolute; ${rectStyle(b.rect)}` : 'display: none;'))}
      onContextMenu={(e: MouseEvent) => {
        e.preventDefault();
        openContextMenu(ctx.menuRoot(), { x: e.clientX, y: e.clientY }, bandMenu(ctx, id));
      }}
    >
      <div
        data-band-body=""
        style={derive(edge, (e) =>
          [
            'position: absolute; inset: 0; background: var(--msui-stage-color); color: var(--msui-text);',
            across(e) ? 'overflow: auto hidden;' : 'overflow: hidden auto;',
          ].join(' '),
        )}
      >
        {content}
      </div>
      <div
        data-band-end=""
        style={derive(edge, (e) =>
          [
            'position: absolute; display: flex; align-items: center; gap: 2px; padding: 0 2px 0 6px; height: 20px;',
            'border-radius: var(--msui-radius-sm); background: var(--msui-surface-raised); color: var(--msui-text);',
            'font-size: var(--msui-text-xs); white-space: nowrap; box-shadow: 0 0 0 1px var(--msui-line);',
            across(e) ? 'right: 4px; top: 2px;' : 'right: 2px; bottom: 4px;',
          ].join(' '),
        )}
      >
        <span data-band-title="">{title}</span>
        {menuButton}
      </div>
    </div>
  );
}
