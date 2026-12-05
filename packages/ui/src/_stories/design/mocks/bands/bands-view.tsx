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
import { Button } from '../../../../components/button/button.js';
import { Icon, type IconName } from '../../../../components/icon/icon.js';
import { Segmented } from '../../../../components/segmented/segmented.js';
import { type Child, drag, For, Show, bind, observeResize } from '../../../../dom/index.js';
import { Stage } from '../../../../stage/stage.js';
import { StageModel } from '../../../../stage/stage-model.js';
import { BandDrag, Compass, wireBandDrag } from './band-drag.js';
import { ColourBarContent, ScaleContent, TrackContent } from './band-content.js';
import { type BandsModel, type Edge, Edges, FoldButton, type Mode, type Rect, TrackFit } from './bands-model.js';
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
  /** The app's own parts in the folded bands' corner stack (they stack with the folded bands' buttons, after them). */
  stackItems?: Child;
  width?: number;
  height?: number;
}

/** What the demo shares with its parts. */
interface Ctx {
  readonly model: BandsModel;
  readonly stage: StageModel;
  readonly rows: State<number>;
  readonly menuRoot: () => HTMLElement;
  /** Hands a band's hover lines to the stage's label (empty: nothing hovered). */
  readonly relay: (e: PointerEvent, lines: readonly string[]) => void;
}

export function BandsDemo(props: BandsDemoProps) {
  const { model } = props;
  const stage = props.stage ?? new StageModel({ background: Canvases.light, empty: false, mark: false });
  const rows = props.rows ?? new State(2);
  const ids = derive(model.bands, (bs) => bs.filter((b) => b.where === 'band').map((b) => b.id), sameIds);
  const off = derive(model.bands, (bs) => bs.filter((b) => b.where === 'off').map((b) => b.id), sameIds);
  const drag = new BandDrag(model);
  const ctx: Ctx = { model, stage, rows, menuRoot: () => main, relay: (e, lines) => relay(e, lines) };
  // the Track's fitter: its content's height follows its rows
  if (model.bands.value.some((b) => b.id === 'track')) bind(rows, (n) => model.setContent('track', TrackFit(n)));

  // The hover relay (shell draft D6's `relayHover`, not built): a move over a band writes the stage's hover lines and is
  // handed to the stage's root, which takes it as over its canvas while `relaying`.
  let relaying = false;
  const stageEl = (
    <Stage
      model={stage}
      canvas={<ShapesCanvas stage={stage} />}
      hoverOver={(t) => relaying || !!t.closest?.('[data-msui-stage-canvas], [data-msui-hover-source]')}
    />
  ) as HTMLElement;
  const relay = (e: PointerEvent, lines: readonly string[]) => {
    stage.setHover(lines);
    relaying = true;
    try {
      stageEl.dispatchEvent(
        new PointerEvent(lines.length ? 'pointermove' : 'pointerleave', {
          clientX: e.clientX,
          clientY: e.clientY,
          buttons: e.buttons,
        }),
      );
    } finally {
      relaying = false;
    }
  };
  // The stage's chrome keeps to the free rectangle (shell draft D6's four-edge insets, not built: the mock insets the
  // stage's chrome layer, its last child, by hand).
  bind(model.layout, (l) => {
    const ink = stageEl.lastElementChild as HTMLElement | null;
    if (!ink) return;
    const t = l.free.y - l.box.y;
    const left = l.free.x - l.box.x;
    const r = l.box.width - l.free.width - left;
    const b = l.box.height - l.free.height - t;
    ink.style.inset = `${t}px ${r}px ${b}px ${left}px`;
  });
  const main = (
    <div
      data-main=""
      data-msui-shell-main=""
      style="position: relative; flex: 1 1 auto; min-width: 0; overflow: hidden; background: var(--msui-stage-color);"
    >
      <div data-stage-box="" style={derive(model.layout, (l) => `position: absolute; ${rectStyle(l.box)}`)}>
        {stageEl}
      </div>
      <div
        data-free=""
        aria-hidden="true"
        style={derive(
          model.layout,
          (l) =>
            `position: absolute; ${rectStyle(l.free)} box-sizing: border-box; pointer-events: none; outline: 1px dashed var(--msui-accent); outline-offset: -4px;`,
        )}
      />
      <div
        data-centre=""
        aria-hidden="true"
        style={derive(
          model.layout,
          (l) =>
            `position: absolute; left: ${l.free.x + l.free.width / 2 - 9}px; top: ${l.free.y + l.free.height / 2 - 9}px; width: 18px; height: 18px; pointer-events: none; transition: left 200ms ease, top 200ms ease; background: linear-gradient(var(--msui-accent), var(--msui-accent)) center / 2px 100% no-repeat, linear-gradient(var(--msui-accent), var(--msui-accent)) center / 100% 2px no-repeat;`,
        )}
      />
      <For each={ids} by={(id) => id}>
        {(id) => <BandView ctx={ctx} id={id} />}
      </For>
      <FoldStack ctx={ctx}>{props.stackItems}</FoldStack>
      <Compass drag={drag} box={derive(model.layout, (l) => l.box)} />
    </div>
  ) as HTMLElement;
  observeResize(main, (entries) => {
    const r = entries[entries.length - 1]?.contentRect;
    if (r) model.setArea(r.width, r.height);
  });

  const canvas = new State<'light' | 'dark'>(stage.background.value === Canvases.dark ? 'dark' : 'light');
  const root = (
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
        <For each={ids} by={(id) => id}>
          {(id) => (
            <Segmented
              label={model.band(id).title}
              options={[
                { value: 'over', label: 'Over' },
                { value: 'push', label: 'Push' },
              ]}
              value={derive(model.bands, (bs) => bs.find((b) => b.id === id)?.mode ?? 'over')}
              onChange={(v) => model.setMode(id, v as Mode)}
            />
          )}
        </For>
        <span data-add-row="" style="display: contents;">
          <Button size="sm" onClick={() => rows.set(rows.value + 1)}>
            Add a track row
          </Button>
        </span>
        {props.controls}
      </div>
      <div
        style={{
          display: 'flex',
          width: `${props.width ?? 640}px`,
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
      <div data-said="" style="min-height: 1.5em; font-size: var(--msui-text-xs); color: var(--msui-text-muted);">
        {drag.said}
      </div>
    </div>
  ) as HTMLElement;
  wireBandDrag(drag, root);
  return root;
}

/**
 * The folded bands' buttons, one stack in a corner of the free rectangle the app picks (`foldCorner`; the stage's
 * corner stack, shell draft D6): 8 px in from its edges, 4 apart, the app's own parts after them, over every band and
 * its fade (the stage's chrome layer is over the bands). A button unfolds its band; a right-click opens its menu.
 */
function FoldStack(props: { ctx: Ctx; children?: Child }) {
  const { model } = props.ctx;
  const place = derive([model.layout, model.foldCorner], (l, c) => {
    const f = l.free;
    const x = c.endsWith('left') ? `left: ${f.x + 8}px;` : `right: ${l.area.width - (f.x + f.width) + 8}px;`;
    const y = c.startsWith('top') ? `top: ${f.y + 8}px;` : `bottom: ${l.area.height - (f.y + f.height) + 8}px;`;
    const dir = c.startsWith('top') ? 'column' : 'column-reverse';
    return `position: absolute; z-index: 5; display: flex; flex-direction: ${dir}; gap: 4px; ${x} ${y}`;
  });
  return (
    <div data-fold-stack="" data-corner={model.foldCorner} style={place}>
      <For each={model.folded} by={(id) => id}>
        {(id) => {
          const b = model.band(id);
          return (
            <button
              type="button"
              data-band-fold="unfold"
              data-for={id}
              aria-label={`Unfold ${b.title}`}
              title={`${b.title}: unfold`}
              style={`width: ${FoldButton}px; height: ${FoldButton}px; display: grid; place-items: center; padding: 0; border: 0; border-radius: var(--msui-radius-sm); background: var(--msui-surface-raised); color: var(--msui-text); box-shadow: 0 0 0 1px var(--msui-line), var(--msui-shadow-float); cursor: pointer;`}
              onClick={() => model.fold(id, false)}
              onContextMenu={(e: MouseEvent) => {
                e.preventDefault();
                openContextMenu(props.ctx.menuRoot(), { x: e.clientX, y: e.clientY }, bandMenu(props.ctx, id));
              }}
            >
              <Icon name={(b.icon ?? 'panel-top') as IconName} />
            </button>
          );
        }}
      </For>
      {props.children}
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
              title="Drag over the content"
              style="cursor: grab; user-select: none; padding: 2px 6px; border-radius: var(--msui-radius-sm); background: var(--msui-surface-raised); box-shadow: inset 0 0 0 1px var(--msui-line);"
            >
              {model.band(id).title}
            </div>
            <span data-put-back={id} style="display: contents;">
              <Button size="xs" variant="ghost" onClick={() => model.putBack(id)}>
                Put back
              </Button>
            </span>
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
  const modes: [Mode, string][] = [
    ['over', 'Over the content'],
    ['push', 'Pushing it'],
  ];
  const items: ContextMenuItem[] = [
    { id: 'fold', label: b.folded ? 'Unfold' : 'Fold', run: () => model.fold(id, !b.folded) },
    ...modes.map(([m, label], i) => ({
      id: m,
      label,
      separated: m === 'over',
      checked: b.mode === m,
      run: () => model.setMode(id, m),
    })),
    {
      id: 'move',
      separated: true,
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

/** The fade past an over band's content (px): a hint of an edge, not a veil (the authors: "a lot more subtle"). */
const Fade = 8;
/** Where it starts: the canvas's colour at this share, fading to none. */
const FadeFrom = 'color-mix(in srgb, var(--msui-stage-color) 70%, transparent)';
const hairline: Record<Edge, string> = { top: '0 -1px 0', bottom: '0 1px 0', left: '-1px 0 0', right: '1px 0 0' };
const fadeStyle: Record<Edge, string> = {
  top: `left: 0; right: 0; top: 100%; height: ${Fade}px; background: linear-gradient(to bottom, ${FadeFrom}, transparent);`,
  bottom: `left: 0; right: 0; bottom: 100%; height: ${Fade}px; background: linear-gradient(to top, ${FadeFrom}, transparent);`,
  left: `top: 0; bottom: 0; left: 100%; width: ${Fade}px; background: linear-gradient(to right, ${FadeFrom}, transparent);`,
  right: `top: 0; bottom: 0; right: 100%; width: ${Fade}px; background: linear-gradient(to left, ${FadeFrom}, transparent);`,
};

const foldGlyph: Record<Edge, string> = { top: '▴', bottom: '▾', left: '◂', right: '▸' };
const unfoldGlyph: Record<Edge, string> = { top: '▾', bottom: '▴', left: '▸', right: '◂' };

const handleStyle: Record<Edge, string> = {
  top: 'left: 0; right: 0; bottom: -3px; height: 6px; cursor: row-resize;',
  bottom: 'left: 0; right: 0; top: -3px; height: 6px; cursor: row-resize;',
  left: 'top: 0; bottom: 0; right: -3px; width: 6px; cursor: col-resize;',
  right: 'top: 0; bottom: 0; left: -3px; width: 6px; cursor: col-resize;',
};

/**
 * The band's inner edge (D10, its size): a drag sets a size the person keeps (at most `maxShare` of the main area, at
 * least one line); a double-click fits its content again.
 */
function ResizeHandle(props: { ctx: Ctx; id: string; edge: ReadonlyState<Edge> }) {
  const { model } = props.ctx;
  const { id } = props;
  const el = (
    <div
      data-resize=""
      role="separator"
      aria-label={`Resize ${model.band(id).title}`}
      style={derive(props.edge, (e) => `position: absolute; z-index: 2; ${handleStyle[e]}`)}
      onDblClick={() => model.fit(id)}
    />
  ) as HTMLElement;
  drag<{ x: number; y: number; size: number; edge: Edge }>(el, {
    start: (e) => {
      if (e.button !== 0) return undefined;
      e.preventDefault();
      const b = model.band(id);
      return { x: e.clientX, y: e.clientY, size: model.layout.value.bands[id]?.size ?? b.content, edge: b.edge };
    },
    move: (e, s) => {
      // growing toward the content: down from the top, up from the bottom, right from the left, left from the right
      const d =
        s.edge === 'top'
          ? e.clientY - s.y
          : s.edge === 'bottom'
            ? s.y - e.clientY
            : s.edge === 'left'
              ? e.clientX - s.x
              : s.x - e.clientX;
      model.setKept(id, s.size + d);
    },
  });
  return el;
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

  // Little chrome (D10): no header; the title, the menu and the fold at its end on hover or focus (and while its menu
  // is open), the menu on a right-click too.
  const hovered = new State(false);
  const focused = new State(false);
  const menuOpen = new State(false);
  const chrome = derive([hovered, focused, menuOpen, data], (h, f, m, d) => (h || f || m) && !d.folded);
  const openMenu = (open: (onClose: () => void) => void) => {
    menuOpen.set(true);
    open(() => menuOpen.set(false));
  };
  // the cell under the pointer, outlined
  let marked: HTMLElement | undefined;
  const mark = (el: HTMLElement | undefined) => {
    if (marked === el) return;
    if (marked) marked.style.outline = '';
    marked = el;
    if (el) el.style.outline = '2px solid var(--msui-text)';
  };
  const plain = 'border: 0; background: transparent; color: inherit; cursor: pointer; padding: 0 4px; font: inherit;';
  const menuButton = (
    <button
      type="button"
      data-band-menu=""
      aria-haspopup="menu"
      aria-label={`${title} menu`}
      style={plain}
      onClick={() => openMenu((onClose) => openMenuBelow(ctx.menuRoot(), menuButton, bandMenu(ctx, id), onClose))}
    >
      ⋯
    </button>
  ) as HTMLElement;
  const foldButton = (folded: boolean) => (
    <button
      type="button"
      data-band-fold={folded ? 'unfold' : 'fold'}
      aria-label={`${folded ? 'Unfold' : 'Fold'} ${title}`}
      style={plain}
      onClick={() => model.fold(id, !folded)}
    >
      {derive(edge, (e) => (folded ? unfoldGlyph[e] : foldGlyph[e]))}
    </button>
  );

  return (
    <div
      data-band={id}
      data-edge={edge}
      data-folded={derive(data, (d) => (d.folded ? '' : undefined))}
      data-msui-theme={derive(stage.ink, (i) => i.theme)}
      style={derive(box, (b) => (b ? `position: absolute; ${rectStyle(b.rect)}` : 'display: none;'))}
      onPointerEnter={() => hovered.set(true)}
      onPointerLeave={(e: PointerEvent) => {
        hovered.set(false);
        mark(undefined);
        ctx.relay(e, []);
      }}
      onPointerMove={(e: PointerEvent) => {
        // what the band points at, labelled where the content's own hover is (D10, D6)
        const at = (e.target as Element).closest?.<HTMLElement>('[data-hover]') ?? undefined;
        mark(at);
        ctx.relay(e, at ? (at.dataset.hover ?? '').split('|') : []);
      }}
      onFocusIn={() => focused.set(true)}
      onFocusOut={(e: FocusEvent) =>
        focused.set(!!(e.relatedTarget as Node | null) && (e.currentTarget as Node).contains(e.relatedTarget as Node))
      }
      onContextMenu={(e: MouseEvent) => {
        e.preventDefault();
        openMenu((onClose) =>
          openContextMenu(ctx.menuRoot(), { x: e.clientX, y: e.clientY }, bandMenu(ctx, id), onClose),
        );
      }}
    >
      <div
        data-band-body=""
        style={derive(data, (d) =>
          [
            'position: absolute; inset: 0; background: var(--msui-stage-color); color: var(--msui-text);',
            'overflow: auto;',
            // pushing: a pane, its hairline on its inner edge
            d.mode === 'push' && !d.folded
              ? `box-shadow: inset ${hairline[d.edge]} var(--msui-line-strong, var(--msui-line));`
              : '',
          ].join(' '),
        )}
      >
        {content}
      </div>
      <Show when={derive(data, (d) => !d.folded)}>{() => <ResizeHandle ctx={ctx} id={id} edge={edge} />}</Show>
      <Show when={derive(data, (d) => (d.mode === 'over' && !d.folded ? d.edge : undefined))}>
        {(e) => (
          // Over: the backdrop fades out past the content over 24 px; the faded part lets the pointer through.
          <div data-fade="" aria-hidden="true" style={`position: absolute; pointer-events: none; ${fadeStyle[e]}`} />
        )}
      </Show>
      <div
        data-band-end=""
        data-shown={derive(chrome, (c) => (c ? '' : undefined))}
        style={derive([edge, chrome], (e, c) =>
          [
            'position: absolute; z-index: 1; display: flex; align-items: center; gap: 2px; padding: 0 2px 0 6px; height: 20px;',
            'border-radius: var(--msui-radius-sm); background: var(--msui-surface-raised); color: var(--msui-text);',
            'font-size: var(--msui-text-xs); white-space: nowrap; box-shadow: 0 0 0 1px var(--msui-line);',
            'transition: opacity 120ms ease;',
            c ? 'opacity: 1;' : 'opacity: 0; pointer-events: none;',
            e === 'top' || e === 'bottom' ? 'right: 4px; top: 2px;' : 'right: 2px; bottom: 4px;',
          ].join(' '),
        )}
      >
        <span data-band-title="" style="cursor: grab;" title="Drag over the content to move it">
          {title}
        </span>
        {menuButton}
        {foldButton(false)}
      </div>
    </div>
  );
}
