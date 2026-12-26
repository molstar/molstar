/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { sameShallow } from '@molstar/core/util/object';
import {
  activity,
  bind,
  type Child,
  deepActiveElement,
  focusables,
  type MaybeReactive,
  observeResize,
  onCleanup,
  on,
  For,
  Show,
  setAttr,
  setStyle,
} from '../dom/index.js';
import { Button } from '../components/button/button.js';
import { ScrollArea } from '../components/scroll-area/scroll-area.js';
import { SegmentedStrip } from '../components/segmented/strip.js';
import { resolveColors } from '../styles/drawing.js';
import { themeOf } from '../styles/theme.js';
import { onThemeChange } from '../styles/theme-change.js';
import { ScopeAttribute } from '../commands/keymap.js';
import { classes } from './_generated/stage.module.css.js';
import { inkIn, type InkTheme, themeForColor } from './canvas-ink.js';
import { type EmptyMark, EmptyStage } from './empty-stage.js';
import { HoverLabel } from '../components/hover-label/hover-label.js';
import type { HoverAt, HoverLabelModel } from '../components/hover-label/hover-label-model.js';
import { idleChrome } from './stage-idle.js';
import { type DrawnRaise, NoRaise, raiseDrawn, type RowBox, type StageDrawn } from './stage-drawn.js';
import type { StageModel } from './stage-model.js';
import type { StageTools } from './stage-tools.js';

/**
 * What covers the stage (px, stage §2): its four edges (the content's rectangle inside it), the bottom edge from its two
 * corners and the top edge from the right one (shared chrome over a pane); each 0 when not given.
 */
export interface StageInsets {
  readonly top?: number;
  readonly right?: number;
  readonly bottom?: number;
  readonly left?: number;
  /** The bottom edge covered from the bottom-left corner (px wide): the bottom row starts past it. */
  readonly bottomLeft?: number;
  /** The bottom edge covered from the bottom-right corner (px wide): the bottom row ends before it. */
  readonly bottomRight?: number;
  /** The top edge covered from the top-right corner (px wide): the toolbar line and the lead's line end before it. */
  readonly topRight?: number;
}

/**
 * What the stage's own chrome takes of its content's rectangle (px, stage §2, A marks layer): from the insets' top to
 * below its toolbar line, and from the insets' bottom to above its bottom row; 0 while one draws nothing.
 */
export interface StageChrome {
  readonly top: number;
  readonly bottom: number;
}

export { DefaultStageLabels, type StageLabels } from './stage-labels.js';

/** The stage's insets as its custom properties, one per edge and corner (stage §2). */
const InsetProps = [
  ['top', '--msui-stage-inset-top'],
  ['right', '--msui-stage-inset-right'],
  ['bottom', '--msui-stage-inset-bottom'],
  ['left', '--msui-stage-inset-left'],
  ['bottomLeft', '--msui-stage-cover-left'],
  ['bottomRight', '--msui-stage-cover-right'],
  ['topRight', '--msui-stage-cover-top-right'],
] as const;

export interface StageProps {
  model: StageModel;
  /** The app's canvas (a WebGL canvas, an SVG, a document): it fills the stage; its role and name are the app's. */
  canvas: Child;
  /**
   * The canvas reached by the keyboard (stage §2, The canvas's keys): its name ("Sample A"), given, the canvas's
   * box is a focusable group in the tab order, with `canvasScope` (the keymap's scope of its keys) and `canvasKeys`
   * (`aria-keyshortcuts`). None: the box is not focusable (an app whose canvas takes no keys, or names itself).
   */
  canvasLabel?: MaybeReactive<string>;
  /** The keymap's scope of the canvas's keys (`data-msui-scope`): what its keys run when the focus is on it. */
  canvasScope?: string;
  /** The canvas's keys as `aria-keyshortcuts` ("R F B Control+A"). */
  canvasKeys?: MaybeReactive<string>;
  /** What the canvas is called as a kind (`aria-roledescription`: "3D view"); default "Canvas". */
  canvasRole?: string;
  /**
   * The toolbar line (stage §2, §3.2): one line over the content's top, `--msui-stage-edge` in from the insets' top, left
   * and right (a `ToolbarLine`); the chrome under it starts below it while it draws anything.
   */
  toolbar?: Child;
  /** A band over the canvas's top (tracks, a ruler), under the toolbar line: its backdrop the canvas's color, fading out. */
  top?: Child;
  /** The top left, below the band (a playback deck). */
  lead?: Child;
  /** The bottom left (the status line). */
  status?: Child;
  /**
   * The bottom centre (what the person works on: chips). The children of a `data-msui-chips` in it are
   * cut to their own `min-width` (px) and no more: without room for that they are hidden whole, the first one first.
   */
  chips?: Child;
  /**
   * The bottom row's slots by id (stage §2): each shows while `StageModel.row` lists it, side by side before the
   * corner's toolbar, in the row's order (the newest nearest the toolbar). Made when it shows, disposed when it goes.
   */
  row?: Readonly<Record<string, () => Child>>;
  /** The bottom right (a `StageToolbar`). */
  corner?: Child;
  /**
   * Whether the corner's toolbar shows (stage §2; default always): the app decides, from what it knows (a pane's
   * status from its layout: shown while active or hovered, so several stages side by side show one toolbar, not one
   * each). Hidden, it fades out and takes no pointer.
   */
  toolbarShown?: MaybeReactive<boolean>;
  /**
   * What of the stage something over it covers (px, stage §2): its edges (`top`, `right`, `bottom`, `left`: docked
   * parts over it, the content's rectangle), and of its bottom edge from each corner (`bottomLeft`, `bottomRight`: a
   * shell's shared chrome over this pane, shell §2.1), of its top from the right one (`topRight`). Every slot keeps clear. The stage does not know what covers it.
   */
  insets?: MaybeReactive<StageInsets>;
  /**
   * The width of the bottom centre kept (px, stage §2; default none), for what `chips` always shows there (a `ScaleBar`)
   * or for what the canvas draws: the status and the corner share the rest, so no message moves the middle. While the
   * status has a row of its own (compact, a bar in the row, no room beside this and the corner) a part in `chips` that
   * is no list of chips stays at the row's middle, or as near it as the corner leaves.
   */
  reserve?: MaybeReactive<number>;
  /**
   * What the canvas itself draws at its bottom edge (stage §2; default nothing), by its place there: the status starts
   * past what is at the left, and `onDrawnRaise` says how far up each goes to be clear of the row (at once, then as it
   * changes; measured once a resize). The row never moves for it.
   */
  drawn?: MaybeReactive<StageDrawn>;
  onDrawnRaise?: (raise: DrawnRaise) => void;
  /**
   * The top right (stage §2), below the band: one column, the hover label first while it is at the top right
   * (`top-right`), then this, stacked (never overlapping: what shows there moves down while the label shows).
   */
  topRight?: Child;
  /** Anything else over the canvas (full size; only its content takes the pointer). */
  overlays?: Child;
  /**
   * What shows on the empty stage (stage §4), the app's; none by default (the mark's wait and `quiet` still run).
   */
  emptyMark?: EmptyMark;
  /**
   * The hover label in place of the stage's own, given what it shows (stage §2); it stands where the model places it, a
   * label at the pointer in the bottom right (following the pointer is the stage's own). `null`: none.
   */
  hoverLabel?: ((model: HoverLabelModel) => Child) | null;
  /** The tools that work by presses and drags (`stageTools`, stage §3.4): offered each press before the canvas. */
  tools?: StageTools;
  /** What the pointer must be over for the hover label: the canvas and `data-msui-hover-source` (the band) by default. */
  hoverOver?: (target: Element) => boolean;
  class?: string;
  // The stage's chrome told out, a marks layer (stage §2, A marks layer)
  /**
   * What its line and its bottom row take (`StageChrome`, measured once a resize, told when it changed): a shell's
   * `setStageChrome`, so the content's rectangle clear of them is known where a camera centres and a card lies.
   */
  onStageChrome?: (chrome: StageChrome) => void;
  /**
   * What an act draws on the picture (stage §2, A marks layer: a crop frame, a scale bar, labels at points): over the
   * canvas and under every chrome slot, the content's rectangle wide (the insets apply); it takes no pointer but where a
   * mark sets `data-msui-hit`. Its children and where they lie are the app's.
   */
  marks?: Child;
}

const overCanvas = (t: Element) => !!t.closest?.('[data-msui-stage-canvas], [data-msui-hover-source]');

/** The least width of the status beside the chips and the corner (48 units, 192): narrower, it has a row of its own. */
const StatusLeast = 48;

/**
 * A slot whose items cut and are marked (stage §2): a line, and the lead (each item on its own); never the toolbar slot,
 * whose line fits rather than cuts (marked, its whole text would show as a tip over its buttons).
 */
const cuts = (el: Element) =>
  (el.classList.contains(classes.line) || el.classList.contains(classes.lead)) &&
  !el.classList.contains(classes.toolbar);

/**
 * The item of a line (a slot that yields by cutting, stage §2) under `target`, marked `data-tip-overflow` unless it
 * names itself (`data-tip`, `data-tip-overflow`, `title`): the tooltip layer then shows its text while it is cut.
 */
function markCut(target: Element | null) {
  let item = target;
  while (item?.parentElement && !cuts(item.parentElement)) item = item.parentElement;
  if (!item?.parentElement || item.closest(`.${classes.ink}`) === null) return;
  if (item.hasAttribute('data-tip') || item.hasAttribute('data-tip-overflow') || item.hasAttribute('title')) return;
  item.setAttribute('data-tip-overflow', '');
}

/** A pinch (ctrl + wheel, a trackpad's) zooms the page unless held: held where the stage zooms its own content. */
const holdPinch = (e: WheelEvent) => {
  if (e.ctrlKey) e.preventDefault();
};
const holdGesture = (e: Event) => e.preventDefault();

const byte = (v: number) => Math.max(0, Math.min(255, Math.round(v)));

/**
 * The ink of a color the model could not read (`CanvasInk.resolved` false, stage §2), through the CSS engine: the
 * stage's computed background (its `var()`s and syntaxes resolved) composited over what is behind it (each background
 * up the tree to the first opaque one, source over in sRGB as CSS blends; past the last, the page's white). A nearly
 * transparent color is the color behind it, not its own. Undefined while not in the page.
 */
function resolveInk(el: Element): InkTheme | undefined {
  if (!el.isConnected) return undefined;
  const view = el.ownerDocument.defaultView;
  if (!view) return undefined;
  // Front to back: what each layer adds, weighted by what still shows through the ones over it (`rest`).
  let r = 0;
  let g = 0;
  let b = 0;
  let rest = 1;
  for (let e: Element | null = el; e && rest > 0; e = e.parentElement) {
    const [c] = resolveColors(el, [view.getComputedStyle(e).backgroundColor]);
    if (!c || c[1] <= 0) continue;
    const w = c[1] * rest;
    r += ((c[0] >> 16) & 0xff) * w;
    g += ((c[0] >> 8) & 0xff) * w;
    b += (c[0] & 0xff) * w;
    rest *= 1 - c[1];
  }
  r += 255 * rest;
  g += 255 * rest;
  b += 255 * rest;
  return themeForColor((byte(r) << 16) | (byte(g) << 8) | byte(b));
}

/**
 * The stage (stage §2): the app's canvas, and over it one layer of chrome in the canvas's ink (`StageModel.ink`: its
 * theme follows the canvas's color, not the UI's, but for high contrast). The layer takes no pointer, only what is in
 * its slots does: the band on top (its faded part lets the pointer through), the empty mark, the lead below the band,
 * the hover label, and the bottom bar (status | chips | corner). It measures the band (`topInset`) and itself (`size`) into the model.
 */
export function Stage(props: StageProps) {
  const { model } = props;
  const hoverOver = props.hoverOver ?? overCanvas;
  /** The hover label at one of its places: the stage's own, or the app's (`hoverLabel`). */
  const hover = (at: HoverAt) => {
    const app = props.hoverLabel;
    if (app === null) return null;
    const here = derive(model.hoverAt, (p) => (app && p === 'cursor' ? 'corner' : p) === at);
    return (
      <Show when={here}>
        {() =>
          app ? app(model.hover) : <HoverLabel model={model.hover} area={() => root} over={hoverOver} placement={at} />
        }
      </Show>
    );
  };
  const canvasBox = (
    <div class={classes.canvas} data-msui-stage-canvas="">
      {props.canvas}
    </div>
  ) as HTMLElement;
  const tools = props.corner === undefined ? null : ((<div class={classes.tools}>{props.corner}</div>) as HTMLElement);
  let bars: HTMLElement | undefined;
  const bottom = (
    <div class={classes.bottom}>
      <div class={`${classes.slot} ${classes.line} ${classes.status}`} data-stage-chrome="">
        {props.status}
      </div>
      <div class={`${classes.slot} ${classes.line} ${classes.chips}`} data-stage-chrome="">
        {props.chips}
      </div>
      <div class={`${classes.slot} ${classes.corner}`} data-stage-chrome="">
        {hover('corner')}
        {props.row === undefined ? null : (
          <div class={`${classes.line} ${classes.row}`} data-msui-stage-row="" ref={(el: HTMLElement) => (bars = el)}>
            <For each={model.row} by={(id) => id}>
              {(id) => props.row?.[id]?.() ?? null}
            </For>
          </div>
        )}
        {tools}
      </div>
    </div>
  ) as HTMLElement;
  const toolbarSlot =
    props.toolbar === undefined
      ? undefined
      : ((
          <div
            class={`${classes.slot} ${classes.line} ${classes.toolbar}`}
            data-msui-stage-toolbar=""
            data-stage-chrome=""
          >
            {props.toolbar}
          </div>
        ) as HTMLElement);
  const band =
    props.top === undefined
      ? undefined
      : (activity(model.band, () => (
          <div class={classes.top}>
            <div class={classes.band}>{props.top}</div>
          </div>
        )) as HTMLElement);
  const ink = (
    <div class={classes.ink}>
      {/* what the tool on draws (stage §3.4): the stage's points, under the marks and every slot */}
      {props.tools ? (
        <Show when={props.tools.tool}>
          {(tool) =>
            tool.draw ? (
              <svg class={classes.toolDrawing} data-msui-tool-drawing="" aria-hidden="true">
                {tool.draw()}
              </svg>
            ) : null
          }
        </Show>
      ) : null}
      {props.marks === undefined ? null : (
        <div class={classes.marks} data-msui-stage-marks="">
          {props.marks}
        </div>
      )}
      {band}
      {toolbarSlot ?? null}
      <EmptyStage model={model} mark={props.emptyMark} />
      {hover('cursor')}
      {/* the lead's line (stage §2): the lead yields to the top-right column, which never cuts (it scrolls) */}
      <div class={classes.upper}>
        {props.lead === undefined ? null : (
          <div class={`${classes.slot} ${classes.lead}`} data-stage-chrome="">
            {props.lead}
          </div>
        )}
        <ScrollArea
          class={classes.topRight}
          contentClass={`${classes.slot} ${classes.topRightParts}`}
          gutter
          data-msui-stage-top-right=""
          data-stage-chrome=""
        >
          {hover('top-right')}
          {props.topRight}
        </ScrollArea>
      </div>
      {bottom}
      {props.overlays === undefined ? null : (
        <div class={`${classes.slot} ${classes.overlays}`} data-stage-chrome="">
          {props.overlays}
        </div>
      )}
    </div>
  ) as HTMLElement;
  const root = (
    <div class={props.class ? `${classes.stage} ${props.class}` : classes.stage} data-msui-stage="">
      {canvasBox}
      {ink}
    </div>
  ) as HTMLElement;

  // The app's color as given; its theme the model's, or, where the model could not read it, the CSS engine's (stage
  // §2): once in the page (now, else at the first measure), and again when the theme around it changes (a `var()`, a
  // `light-dark()` or a translucent color over the page's background follows the theme); a few style reads, only then.
  let resolving = false;
  let unresolved = false;
  const resolve = () => {
    unresolved = false;
    const theme = resolveInk(root);
    if (theme) setAttr(ink, 'data-msui-theme', inkIn(theme, model.uiTheme.value));
    else unresolved = !root.isConnected;
  };
  // The canvas's color shared with the shell's main area it sits in (stage §2): the area paints it, so what shows past
  // the stage (a closed panel's room before the canvas follows, the panes beside it, the top band's) is the canvas,
  // not the shell's gray (the author: "the main part of the shell should have the same background as the canvas").
  // Written where the stage is now (it moves between the desktop and compact layouts), taken back when it goes.
  let color = '';
  let shared: HTMLElement | undefined;
  const share = () => {
    const main = root.closest<HTMLElement>('[data-msui-shell-main]') ?? undefined;
    if (shared && shared !== main) shared.style.removeProperty('--msui-stage-color');
    shared = main;
    if (main && main.style.getPropertyValue('--msui-stage-color') !== color)
      main.style.setProperty('--msui-stage-color', color);
  };
  onCleanup(() => shared?.style.removeProperty('--msui-stage-color'));
  // once placed (its parents, not the page: `closest` needs no layout), and again at each measure (a move)
  queueMicrotask(share);
  // The theme of the UI it is in, told to the model (the ink of a dark canvas in high contrast): as the color is, once
  // placed and at each measure, and at each switch.
  const around = () => model.setUiTheme(themeOf(root));
  queueMicrotask(around);
  bind(model.ink, (v) => {
    setStyle(root, '--msui-stage-color', v.color);
    color = v.color;
    share();
    setAttr(ink, 'data-msui-theme', v.theme);
    resolving = !v.resolved;
    if (resolving) resolve();
    else unresolved = false;
  });
  onThemeChange(root, () => {
    around();
    if (resolving) resolve();
  });
  bind(model.quiet, (q) => setAttr(canvasBox, 'data-quiet', q));
  // the canvas's keyboard path (stage §2): a named, focusable group in the tab order, its keys in its scope
  if (props.canvasLabel !== undefined) {
    canvasBox.tabIndex = 0;
    canvasBox.setAttribute('role', 'group');
    canvasBox.setAttribute('aria-roledescription', props.canvasRole ?? 'Canvas');
    if (props.canvasScope) canvasBox.setAttribute(ScopeAttribute, props.canvasScope);
    bind(props.canvasLabel, (l) => setAttr(canvasBox, 'aria-label', l));
    if (props.canvasKeys !== undefined)
      bind(props.canvasKeys, (k) => setAttr(canvasBox, 'aria-keyshortcuts', k || false));
  }
  // before the tools': a touch that ends idle is no tool's press
  idleChrome(root, ink, model);
  props.tools?.attach(canvasBox, root);
  bind(model.compact, (c) => setAttr(root, 'data-compact', c));
  // The size the model is told (stage §1): the stage's box, its width less what covers its left and right edges, so a
  // stage beside a docked column is compact by the room it has (under a shell, the free rectangle's width), not by its
  // whole width; with no insets, its box. Written at each resize and each change of the insets.
  let boxWidth = 0;
  let boxHeight = 0;
  let covered = 0;
  let coveredBelow = 0;
  let coveredLeft = 0;
  let drawnLeft = 0;
  let reserved = 0;
  let toolsWidth = 0;
  let cornerWidth = 0;
  const [statusSlot, chipsSlot, cornerSlot] = bottom.children as unknown as HTMLElement[];
  // What the bottom row holds (stage §2, Who yields): the chips' least told to its columns; no room on one row for that,
  // the corner and a least of the status, the status on its own (`data-stacked`); no room for the chips beside the
  // corner there, whole ones out, the first first. From the widths measured and the chips' styles: no layout is read.
  const fitRow = () => {
    if (boxWidth <= 0) return;
    const gap = Number.parseFloat(getComputedStyle(bottom).columnGap) || 8;
    const styles = getComputedStyle(root);
    const px = (name: string, or: number) => Number.parseFloat(styles.getPropertyValue(name)) || or;
    const free = boxWidth - covered - coveredBelow - 2 * px('--msui-stage-edge', 8);
    const list = chipsSlot.querySelector<HTMLElement>('[data-msui-chips]');
    const chips = list ? ([...list.children] as HTMLElement[]) : [];
    const between = (list && Number.parseFloat(getComputedStyle(list).columnGap)) || 0;
    const widths = chips.map((c) => Math.ceil(Number.parseFloat(getComputedStyle(c).minWidth) || 0));
    const least = widths.reduce((sum, w) => sum + w, Math.max(0, chips.length - 1) * between);
    setStyle(root, '--msui-stage-chips-least', `${least}px`);
    // the status's own side of the row, as its rule caps it, past what the canvas draws at the left
    const past = Math.max(0, drawnLeft - coveredLeft - px('--msui-stage-edge', 8));
    const beside = free - toolsWidth - Math.max(reserved, least) - 2 * gap;
    const side = reserved > 0 ? Math.min(beside, (free - reserved) / 2 - gap) : beside;
    const stacked = statusSlot.hasChildNodes() && side - past < StatusLeast * px('--msui-unit', 4);
    setAttr(root, 'data-stacked', stacked);
    const barred = !!bars?.firstElementChild;
    let room =
      stacked || barred || model.compact.value
        ? free - gap - (barred ? cornerWidth : toolsWidth)
        : Number.POSITIVE_INFINITY;
    const active = deepActiveElement(root.ownerDocument) ?? null;
    let lost = false;
    for (let i = chips.length - 1; i >= 0; i--) {
      room -= widths[i];
      setAttr(chips[i], 'hidden', room < 0);
      lost ||= room < 0 && chips[i].contains(active);
      room -= between;
    }
    // the focus of a chip that went, to one still there, else to the canvas that takes keys (dom §7)
    if (lost) (focusables(chipsSlot)[0] ?? (canvasBox.tabIndex >= 0 ? canvasBox : undefined))?.focus();
  };
  const tellSize = () => model.setSize(boxWidth > 0 ? Math.max(1, boxWidth - covered) : 0, boxHeight);
  // Every slot keeps to the insets (stage §2): written as custom properties, the slots' rules add them.
  bind(props.insets ?? {}, (i) => {
    for (const [key, name] of InsetProps) setStyle(root, name, `${Math.max(0, i[key] ?? 0)}px`);
    const c = Math.max(0, i.left ?? 0) + Math.max(0, i.right ?? 0);
    const below = Math.max(0, i.bottomLeft ?? 0) + Math.max(0, i.bottomRight ?? 0);
    coveredLeft = Math.max(0, i.left ?? 0) + Math.max(0, i.bottomLeft ?? 0);
    if (c === covered && below === coveredBelow) return;
    const told = c === covered;
    covered = c;
    coveredBelow = below;
    if (!told) tellSize();
    fitRow();
  });
  bind(props.reserve ?? 0, (px) => {
    setStyle(root, '--msui-stage-reserve', `${px}px`);
    setAttr(root, 'data-reserve', px > 0);
    reserved = Math.max(0, px);
    fitRow();
  });
  // What the canvas draws at its bottom edge (stage §2): the row's parts measured as one of them resizes, what is drawn
  // told how far up it goes when that changed. The hover label comes and goes with the pointer: it raises nothing.
  let raised: DrawnRaise | undefined;
  let drawn: StageDrawn = {};
  const tellRaise = () => {
    const told = props.onDrawnRaise;
    if (!told) return;
    const at = root.getBoundingClientRect();
    if (at.width <= 0) return;
    let next = NoRaise;
    if (drawn.left || drawn.middle || drawn.right) {
      const row: RowBox[] = [];
      const add = (el: Element | null | undefined, status = false) => {
        const b = el?.getBoundingClientRect();
        if (b && b.width > 0 && b.height > 0)
          row.push({
            left: b.left - at.left,
            right: b.right - at.left,
            bottom: at.bottom - b.bottom,
            top: at.bottom - b.top,
            status,
          });
      };
      for (const el of statusSlot.children) add(el, true);
      for (const el of chipsSlot.children) add(el);
      for (const el of bars?.children ?? []) add(el);
      add(tools);
      next = raiseDrawn(drawn, at.width, row);
    }
    if (raised && raised.left === next.left && raised.middle === next.middle && raised.right === next.right) return;
    raised = next;
    told(next);
  };
  if (props.drawn !== undefined) {
    bind(props.drawn, (d) => {
      drawn = d;
      drawnLeft = d.left?.width ?? 0;
      setStyle(root, '--msui-stage-drawn-left', `${drawnLeft}px`);
      fitRow();
      tellRaise();
    });
    // the canvas outlives its stage: back on the edge
    onCleanup(() => props.onDrawnRaise?.(NoRaise));
  }
  // The toolbar shown or not is the app's (stage §2): it gives a value or a state, the stage follows it.
  bind(props.toolbarShown ?? true, (shown) => setAttr(root, 'data-toolbar', shown ? false : 'hidden'));
  bind(model.topInset, (px) => setStyle(root, '--msui-stage-top-inset', `${px}px`));
  if (band) bind(model.band, (shown) => setAttr(band, 'hidden', !shown));

  // Measured into the model: the stage's size, and the band's height (its content: the fade is drawn past it). One
  // observer each, its entries' sizes read (no layout forced).
  observeResize(root, (entries) => {
    const r = entries[entries.length - 1]?.contentRect;
    if (r) {
      boxWidth = r.width;
      boxHeight = r.height;
      tellSize();
      fitRow();
    }
    share();
    around();
    if (unresolved) resolve();
  });
  if (props.drawn !== undefined) {
    // after the stage's own size is read
    for (const el of [root, bottom, statusSlot, chipsSlot, cornerSlot]) observeResize(el, tellRaise);
    if (tools) observeResize(tools, tellRaise);
  }
  // The bottom row's height (stage §2): the lead's line ends above it, so a tall top-right column scrolls before it
  // reaches the row. Written when it changed, once a resize.
  let bottomHeight = -1;
  observeResize(bottom, (entries) => {
    const r = entries[entries.length - 1]?.contentRect;
    const h = r ? Math.round(r.height) : 0;
    if (h === bottomHeight) return;
    bottomHeight = h;
    setStyle(root, '--msui-stage-bottom-height', `${h}px`);
    tellChrome();
  });
  // The corner's width (stage §2): what the status leaves it, as the corner never yields. Read from the entry, written
  // when it changed; a whole pixel, up, so the status never reaches it.
  if (tools) {
    observeResize(tools, (entries) => {
      const r = entries[entries.length - 1]?.contentRect;
      if (!r) return;
      toolsWidth = Math.ceil(r.width);
      setStyle(root, '--msui-stage-corner-width', `${toolsWidth}px`);
      fitRow();
    });
  }
  // With a bar in it (`row`) the corner takes what it needs, the chips the rest.
  if (bars) {
    observeResize(cornerSlot, (entries) => {
      const r = entries[entries.length - 1]?.contentRect;
      if (!r || Math.ceil(r.width) === cornerWidth) return;
      cornerWidth = Math.ceil(r.width);
      if (bars?.firstElementChild) fitRow();
    });
  }
  // The chips come and go, a bar too: fitted again before the next paint.
  if (typeof MutationObserver !== 'undefined') {
    const changed = new MutationObserver(fitRow);
    changed.observe(chipsSlot, { childList: true, subtree: true });
    if (bars) changed.observe(bars, { childList: true });
    onCleanup(() => changed.disconnect());
  }
  // What the line and the bottom row take (stage §2, A marks layer): each with the edge it keeps, 0 while it draws
  // nothing; told when it changed (the line's height measured once a resize, the edge read then).
  let lineHeight = 0;
  let told: StageChrome | undefined;
  const tellChrome = () => {
    if (!props.onStageChrome) return;
    const edge = Number.parseFloat(getComputedStyle(root).getPropertyValue('--msui-stage-edge')) || 8;
    const top = toolbarSlot?.firstElementChild && lineHeight > 0 ? Math.round(edge + lineHeight) : 0;
    const bottom = bottomHeight > 0 ? Math.round(edge + bottomHeight) : 0;
    if (told && told.top === top && told.bottom === bottom) return;
    told = { top, bottom };
    props.onStageChrome(told);
  };
  if (toolbarSlot && props.onStageChrome) {
    observeResize(toolbarSlot, (entries) => {
      const r = entries[entries.length - 1]?.contentRect;
      lineHeight = r ? r.height : 0;
      tellChrome();
    });
  }
  if (band) {
    observeResize(band.firstElementChild ?? band, (entries) => {
      const r = entries[entries.length - 1]?.contentRect;
      if (r && model.band.value) model.setTopInset(r.height);
    });
  }

  // A cut item shows its whole text on hover (stage §2, the tooltip layer's `data-tip-overflow`): an item of a line
  // that names nothing of its own is marked as the pointer comes to it (before the layer's listener on its root sees
  // the same move), so the tip shows only while it is cut.
  on(ink, 'pointerover', (e) => markCut(e.target as Element | null), { capture: true });

  // A pinch is held over the canvas and the bottom bar only (non-passive there, passive everywhere else: a wheel over
  // the band or a panel scrolls without waiting on a listener); Safari's gestures on the root.
  on<WheelEvent>(canvasBox, 'wheel', holdPinch, { passive: false });
  on<WheelEvent>(bottom, 'wheel', holdPinch, { passive: false });
  on(root, 'gesturestart', holdGesture);
  on(root, 'gesturechange', holdGesture);
  on(root, 'gestureend', holdGesture);
  return root;
}

export type { DrawnRaise, DrawnSize, StageDrawn } from './stage-drawn.js';

/** The tool on, as its chip says it (the plugin's active tool). */
export interface StageTool {
  /** Its name ("Measure", "Clip"). */
  readonly title: string;
  /** What to click ("Click two points for a distance"). */
  readonly hint: string;
  /** What it has so far ("1 of 2 picked"), live; none: nothing to tell. */
  readonly status?: ReadonlyState<string | undefined>;
  /** Its modes (the measure tool's kinds), the one on `value`: chosen on the chip (`onMode`). */
  readonly modes?: {
    readonly options: readonly { readonly value: string; readonly label: string }[];
    readonly value: string;
  };
}

export interface ToolChipProps {
  /** The tool on; none: nothing shows. */
  readonly tool: ReadonlyState<StageTool | undefined>;
  /** Done: the tool ends, what it made kept (its `tool.clear`); Escape on the canvas does the same. */
  onDone(): void;
  /** Another of its modes chosen (the tool again in that mode). */
  onMode?(value: string): void;
  /**
   * Where it is (stage §3.3): `over` the canvas (default: a pill at the top centre, its text wrapping), or on the
   * toolbar `line`, after its options (one line, never cut: the line's other segments yield).
   */
  placement?: 'over' | 'line';
}

/**
 * The active tool's chip over the canvas (stage §3.3), for a stage's `overlays`, one for every tool (measure, clip,
 * move): a raised pill at the top centre, its modes (a strip: the measure tool's kinds), its name, what to click and what it has so far (the text whole: it wraps),
 * the Escape key named, and Done; a polite live region, so a reader hears it change. Only while a tool is on.
 */
export function ToolChip(props: ToolChipProps) {
  const of = <T,>(f: (tool: StageTool) => T) => derive(props.tool, (t) => t && f(t));
  // The chip stays while a tool is on, what it says followed in place: a mode chosen by a key keeps the focus, and a
  // reader hears the words that changed. Only its strip is another one, with other modes.
  const modes = derive(props.tool, (t) => t?.modes && { title: t.title, options: t.modes.options }, sameModes);
  return (
    <Show when={of(() => true)}>
      {() => (
        <div class={classes.hint} data-stage-hint="" data-tool-chip="" data-placement={props.placement ?? 'over'}>
          <Show when={modes}>
            {(m) => (
              <SegmentedStrip
                options={m.options}
                value={of((t) => t.modes?.value)}
                onChange={(v) => props.onMode?.(v)}
                bare
                class={classes.hintModes}
                aria-label={`${m.title} mode`}
              />
            )}
          </Show>
          {/* only its words are the live region: the strip and Done are controls, never read out on a change */}
          <span class={classes.hintText} role="status" aria-live="polite">
            <strong class={classes.hintTitle}>{of((t) => t.title)}</strong> {of((t) => t.hint)}
            <Show when={of((t) => t.status)}>
              {(status) => <Show when={status}>{(s) => <span class={classes.hintStatus}> · {s}</span>}</Show>}
            </Show>
          </span>
          <kbd class={classes.hintKey} title="Escape ends it">
            Esc
          </kbd>
          <Button
            variant="ghost"
            title={of((t) => `End ${t.title.toLowerCase()} (Escape)`)}
            onClick={() => props.onDone()}
          >
            Done
          </Button>
        </div>
      )}
    </Show>
  );
}

type ChipModes = { readonly title: string; readonly options: NonNullable<StageTool['modes']>['options'] };

/** The same strip: a tool's name and its modes, whatever arrays they come in. */
const sameModes = (a: ChipModes | undefined, b: ChipModes | undefined) =>
  a === b ||
  (!!a &&
    !!b &&
    a.title === b.title &&
    a.options.length === b.options.length &&
    a.options.every((o, i) => sameShallow(o, b.options[i])));
