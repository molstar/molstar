/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The bands' view (shell §2.1, Bands): each band at its box (`ShellBands.geometry`, the model's: never measured), over
// the content (its backdrop the content's colour, fading past it over `--msui-stage-band-fade`, the faded part taking no
// pointer) or pushing it (a pane at that edge, its hairline; the region's tree inset by the pushing bands).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { isMenuKey } from '../keys/keys.js';
import {
  bind,
  DomHost,
  drag,
  For,
  frameState,
  observeResize,
  on,
  onCleanup,
  Show,
  setAttr,
  setStyle,
  watch,
} from '../dom/index.js';
import { classes } from './_generated/bands.module.css.js';
import { type MenuItem, type MenuAt, openMenu } from '../components/context-menu/context-menu.js';
import { Button } from '../components/button/button.js';
import { CutLine, CutText } from '../components/cut-text/cut-text.js';
import { ScrollArea } from '../components/scroll-area/scroll-area.js';
import { Icon, type IconName } from '../components/icon/icon.js';
import { across, type BandBox, type BandGeometry, chromeInside, NoBands, stackShift } from './bands.js';
import { putBackMenu } from './view-menu.js';
import { type CornerPart, CornerStack, type StageCorner } from '../components/corner-stack/corner-stack.js';
import { relayHover } from '../components/hover-label/hover-label.js';
import { type BandHeader, DefaultBandEdges, UnmeasuredArea } from './shell-types.js';
import { bandOf, bandsOf, type Side, type ViewRef } from './layout.js';
import { focusOnceDrawn, KeptFrame } from './kept-frame.js';
import type { ShellModel } from './shell-model.js';
import { offEdge } from './view-placement.js';
import type { PartView } from './part-view.js';
import type { ViewBodies } from './view-bodies.js';

const sameRefs = (a: readonly ViewRef[], b: readonly ViewRef[]) =>
  a.length === b.length && a.every((r, i) => r === b[i]);

/** The bands that show (registered, not absent, not hidden), folded or not, in their order. */
function shownBands(shell: ShellModel): ReadonlyState<readonly ViewRef[]> {
  return derive(
    [shell.layout, shell.views, shell.absent],
    (l) => bandsOf(l).flatMap((b) => (shell.shows(b.views[0]) ? [b.views[0]] : [])),
    sameRefs,
  );
}

/**
 * The bands over the main area (shell §2.1, Bands): a layer in the main area's px, over the region, under a view over
 * the content and the windows; it takes no pointer but its bands.
 */
export function BandsLayer(props: {
  shell: ShellModel;
  bodies: ViewBodies;
  /** The app's own parts in the folded bands' corner stack, after them (`ShellViewProps.bandCorner`). */
  parts?: readonly CornerPart[] | ReadonlyState<readonly CornerPart[]>;
}) {
  const { shell } = props;
  return (
    <div class={classes.layer} data-msui-bands="">
      <For each={shownBands(shell)} by={(ref) => ref}>
        {(ref) => <Band shell={shell} bodies={props.bodies} ref={ref} />}
      </For>
      <FoldStack shell={shell} parts={props.parts} />
    </div>
  );
}

const sameParts = (a: readonly CornerPart[], b: readonly CornerPart[]) =>
  a.length === b.length && a.every((p, i) => p === b[i]);

/** The folded bands' parts (one made per band while it is folded: a keyed list keeps its view), the app's after. */
function foldedParts(
  shell: ShellModel,
  appParts?: readonly CornerPart[] | ReadonlyState<readonly CornerPart[]>,
): ReadonlyState<readonly CornerPart[]> {
  const made = new Map<ViewRef, CornerPart>();
  const folded = derive([shell.layout, shell.views, shell.absent], (l) => shell.bands.folded(l), sameRefs);
  const own = appParts === undefined ? undefined : 'value' in appParts ? appParts : new State(appParts);
  return derive(
    [folded, own ?? new State<readonly CornerPart[]>([])],
    (refs, app) => {
      for (const r of [...made.keys()]) if (!refs.includes(r)) made.delete(r);
      const list = refs.map((ref) => {
        let p = made.get(ref);
        if (!p) made.set(ref, (p = { id: `band:${ref}`, view: () => <FoldedBand shell={shell} ref={ref} /> }));
        return p;
      });
      return [...list, ...(app as readonly CornerPart[])];
    },
    sameParts,
  );
}

/**
 * The folded bands' buttons where the app places them (`band.foldTo: 'app'`; shell §2.1, Bands): a corner stack of its
 * `corner` (default the top right), say first in its stage's top-right column; none under a `replace`.
 */
export function FoldedBands(props: { shell: ShellModel; corner?: StageCorner }) {
  const { shell } = props;
  const away = derive(shell.maximized, (m) => !!m && m !== 'content');
  const parts = derive([foldedParts(shell), away], (p, a) => (a ? NoParts : p), sameParts);
  return (
    <div data-band-stack="" data-corner="app">
      <CornerStack parts={parts} corner={props.corner ?? 'top-right'} />
    </div>
  );
}

const NoParts: readonly CornerPart[] = [];

/**
 * The folded bands' buttons (shell §2.1, Bands): one corner stack (`CornerStack`, corner-stack §1) in the corner the app picks
 * (`band.foldTo`), `--msui-stage-edge` in from the content's share, over every band and its fade; the app's own parts in
 * it after the folded bands, in their order. A folded band always has its button (behind "N more" past `max`).
 */
function FoldStack(props: { shell: ShellModel; parts?: readonly CornerPart[] | ReadonlyState<readonly CornerPart[]> }) {
  const { shell } = props;
  const corner = shell.bands.foldTo;
  // the app places the folded bands itself (`FoldedBands`)
  if (corner === 'app') return null;
  const parts = foldedParts(shell, props.parts);
  const el = (
    <div class={classes.stack} data-band-stack="" data-corner={corner}>
      <CornerStack parts={parts} corner={corner} />
    </div>
  ) as HTMLElement;
  // none under a `replace` (the content away under the view: its bands too)
  const away = derive(shell.maximized, (m) => !!m && m !== 'content');
  const shown = derive([parts, away], (p, a) => p.length > 0 && !a);
  // its corner of the content's share (the content's own edge, past the bands), `--msui-stage-edge` (8) in: computed
  // from the model (never measured), followed only while it shows (a layout write with nothing folded reads nothing);
  // further in past an open band's own buttons
  watch([shown, shell.layout, shell.bands.geometry, shell.area], () => {
    if (!shown.value) return;
    const f = shell.contentRect.value;
    const a = shell.area.value;
    const width = a.width > 0 ? a.width : UnmeasuredArea.width;
    const height = a.height > 0 ? a.height : UnmeasuredArea.height;
    const top = corner.startsWith('top');
    const left = corner.endsWith('left');
    // past an open band's fold and menu, neither over the other
    const s = stackShift(shell, shell.bands.geometry.value.boxes, corner);
    const inX = Edge + s.x;
    const inY = Edge + s.y;
    setStyle(el, 'top', top ? `${f.y + inY}px` : '');
    setStyle(el, 'bottom', top ? '' : `${height - f.y - f.height + inY}px`);
    setStyle(el, 'left', left ? `${f.x + inX}px` : '');
    setStyle(el, 'right', left ? '' : `${width - f.x - f.width + inX}px`);
  });
  setAttr(el, 'hidden', true);
  watch([shown], () => setAttr(el, 'hidden', !shown.value));
  return el;
}

/** The stage's edge (px, `--msui-stage-edge`): the corner stack's inset from the free rectangle. */
const Edge = 8;

/** A folded band's button: its icon, its title as the tip, a press unfolds it, its menu on a right-click. */
function FoldedBand(props: { shell: ShellModel; ref: ViewRef }) {
  const { shell, ref } = props;
  const def = shell.view(ref);
  const title = shell.paneTitle(ref);
  const el = (
    <span data-band-fold="unfold" data-band-ref={ref}>
      <Button
        variant="ghost"
        icon={<Icon name={def?.icon ?? 'panel-top'} />}
        title={title}
        aria-label={derive(title, (t) => shell.labels.unfoldBand(t))}
        class={classes.button}
        onClick={() => shell.bands.fold(ref, false, P)}
      />
    </span>
  ) as HTMLElement;
  on<MouseEvent>(el, 'contextmenu', (e) => {
    e.preventDefault();
    openBandMenu(shell, ref, el, { x: e.clientX, y: e.clientY });
  });
  on<KeyboardEvent>(el, 'keydown', (e) => {
    if (!isMenuKey(e)) return;
    e.preventDefault();
    openBandMenu(shell, ref, el, { below: el });
  });
  return el;
}

/** One band: its box, its mode, its body (the view's, kept across moves), its fade when over the content. */
function Band(props: { shell: ShellModel; bodies: ViewBodies; ref: ViewRef }) {
  const { shell, ref } = props;
  const box = derive(shell.bands.geometry, (g) => g.boxes.find((b) => b.ref === ref), sameBox);
  const mode = derive(box, (b) => b?.mode ?? 'over');
  const title = shell.paneTitle(ref);
  const shown = new State(false);
  // its header line, when the view has one (shell §2.1, A band's header): the end chrome's fold not drawn then
  const header = shell.view(ref)?.band?.header;
  const el = (
    <section
      class={classes.band}
      data-band={ref}
      data-header={header ? '' : undefined}
      style={`--msui-band-end: ${shell.view(ref)?.band?.end ?? 0}px`}
    >
      {header ? <BandHead shell={shell} ref={ref} header={header} box={box} /> : null}
      {/* across the content it scrolls down, on a side across; at its end the wheel goes on to the page */}
      <ScrollArea
        class={classes.body}
        contentClass={classes.content}
        axis={derive(box, (b) => (b && !across(b.edge) ? 'x' : 'y'))}
        chain
        gutter
        fade={false}
        data-band-body=""
      >
        <KeptFrame
          shell={shell}
          bodies={props.bodies}
          ref={ref}
          placement="band"
          head="none"
          open={derive(box, (b) => !!b && !b.folded)}
          // folded with the focus in it (dom §7): to its folded button once drawn, wherever its stack is (the app's place
          // too), else its stack's "N more" it is behind; with no stack (a pane maximized over the content), the main area;
          // folded to its header line, to its header's fold
          returnFocus={focusOnceDrawn(box, () => {
            const root = el.getRootNode() as ParentNode;
            if (box.value?.folded) return el.querySelector<HTMLElement>('[data-band-header] [data-band-fold] button');
            return box.value
              ? null
              : (root.querySelector<HTMLElement>(`[data-band-ref="${CSS.escape(ref)}"] button`) ??
                  root.querySelector<HTMLElement>('[data-band-stack] [aria-expanded]'));
          })}
        />
      </ScrollArea>
      <Show when={derive(mode, (m) => m === 'over')}>
        {() => <div class={classes.fade} data-band-fade="" aria-hidden="true" />}
      </Show>
      {/* folded to its header line: no resize bar (its kept size stays) */}
      <BandResize shell={shell} ref={ref} box={derive(box, (b) => (b?.folded ? undefined : b))} />
      {header ? null : <BandEnd shell={shell} ref={ref} box={box} shown={shown} />}
    </section>
  ) as HTMLElement;
  // Hover from a band (shell §2.1, Bands; stage §2, the relay): the pointer over it drives the content's stage's hover
  // label, as the content's own hover does; the stage found as the pointer comes (it is the app's, made after the shell)
  let relay: { stage: Element; stop: () => void } | undefined;
  on(el, 'pointerenter', () => {
    const stage = el.closest('[data-msui-shell-main]')?.querySelector('[data-msui-stage]');
    if (relay && relay.stage === stage && stage.isConnected) return;
    relay?.stop();
    relay = stage ? { stage, stop: relayHover(el, stage) } : undefined;
  });
  onCleanup(() => relay?.stop());
  // its end's chrome while the pointer is over it (or on its way to it) or the focus in it
  const hovered = hoverOrFocus(el, () => box.value?.edge);
  bind(hovered, (h) => shown.set(h));
  // its menu on a right-click anywhere on it, and Shift+F10 (or the menu key) with the focus in it
  on<MouseEvent>(el, 'contextmenu', (e) => {
    if (e.defaultPrevented) return;
    e.preventDefault();
    openBandMenu(shell, ref, el, { x: e.clientX, y: e.clientY });
  });
  on<KeyboardEvent>(el, 'keydown', (e) => {
    if (e.defaultPrevented || !isMenuKey(e)) return;
    e.preventDefault();
    openBandMenu(shell, ref, el, { below: e.target as Element });
  });
  bind(title, (t) => setAttr(el, 'aria-label', t));
  // The fit (shell §2.1, Bands): what its content measures across its edge, told to the model while it shows (its size
  // is its content's, at most its cap, unless the person keeps one); one observer, its size read (no layout forced).
  const frame = el.querySelector<HTMLElement>('[data-band-body] > *') ?? undefined;
  const measure = () => {
    const b = box.value;
    if (!b || !frame) return;
    const px = across(b.edge) ? frame.clientHeight : frame.clientWidth;
    if (px > 0) shell.bands.setContent(ref, px);
  };
  observeResize(frame, measure);
  onCleanup(() => shell.bands.setContent(ref, undefined));
  watch([box], () => {
    const b = box.value;
    // folded (no box): it takes no room, its button is in the corner stack
    setAttr(el, 'hidden', !b);
    if (!b) return;
    setAttr(el, 'data-edge', b.edge);
    setAttr(el, 'data-mode', b.mode);
    setStyle(el, 'left', `${b.rect.x}px`);
    setStyle(el, 'top', `${b.rect.y}px`);
    setStyle(el, 'width', `${b.rect.width}px`);
    setStyle(el, 'height', `${b.rect.height}px`);
  });
  return el;
}

/** A band's fold button's icon: toward its edge. */
export const foldIconOf = (edge: Side): IconName =>
  edge === 'top'
    ? 'chevron-up'
    : edge === 'bottom'
      ? 'chevron-down'
      : edge === 'left'
        ? 'chevron-left'
        : 'chevron-right';

const EdgeIcons: Record<Side, IconName> = {
  top: 'panel-top',
  bottom: 'panel-bottom',
  left: 'panel-left',
  right: 'panel-right',
};

/** A menu's rows are the person's acts (docking L1). */
const P = { by: 'person' } as const;

/**
 * A band's menu (shell §2.1, Bands): Fold; Over the content or Pushing it (a choice); Move to › its other edges (a
 * refused one greyed with its reason), Nearer the edge (not for the nearest); Hide (a view the person may remove; Put
 * back returns it); Put back › every hidden view. The layout rows only where the person may move it.
 */
export function bandMenu(shell: ShellModel, ref: ViewRef): MenuItem[] {
  const band = shell.bands.of(ref);
  const def = shell.view(ref);
  if (!band || !def) return [];
  const t = shell.labels;
  const items: MenuItem[] = [];
  const title = shell.paneTitle(ref).value;
  // an open band's Fold is the button at its end, never repeated here; a folded band's button opens this menu
  if (band.folded) {
    items.push({
      id: 'band-fold',
      label: t.unfoldBand(title),
      icon: foldIconOf(band.edge),
      run: () => shell.bands.fold(ref, false, P),
    });
  }
  if (shell.mayMove(ref)) {
    const mode = shell.bands.modeOf(ref);
    items.push(
      {
        id: 'band-over',
        label: t.bandOver,
        icon: 'layers',
        choice: true,
        on: mode === 'over',
        separated: items.length > 0,
        run: () => shell.bands.setMode(ref, 'over', P),
      },
      {
        id: 'band-push',
        label: t.bandPush,
        icon: 'panel-top',
        choice: true,
        on: mode === 'push',
        run: () => shell.bands.setMode(ref, 'push', P),
      },
    );
    const edges = (['top', 'bottom', 'left', 'right'] as const).filter((e) => e !== band.edge);
    items.push({
      id: 'band-move',
      label: t.moveTo,
      icon: 'move-3d',
      separated: true,
      items: edges.map((edge) => {
        const no = edgeRefusal(shell, ref, edge);
        return {
          id: `band-edge:${edge}`,
          label: t.bandEdge(edge),
          icon: EdgeIcons[edge],
          ...(no ? { reason: no } : {}),
          run: () => toEdge(shell, ref, edge),
        };
      }),
    });
    if (!shell.bands.nearest(ref)) {
      items.push({ id: 'band-nearer', label: t.bandNearer, icon: 'arrow-up', run: () => shell.bands.nearer(ref, P) });
    }
  }
  if (def.removable !== false) {
    items.push({
      id: 'band-hide',
      label: t.hide,
      icon: 'eye-off',
      separated: items.length > 0,
      run: () => shell.close(ref, P),
    });
  }
  const back = putBackMenu(shell);
  if (back) items.push(back);
  return items;
}

/** Opens a band's menu at `at` (its rows read now). */
function openBandMenu(shell: ShellModel, ref: ViewRef, from: Element, at: MenuAt): void {
  const items = bandMenu(shell, ref);
  if (items.length) openMenu(at, items, { from });
}

/**
 * A band's little chrome (shell §2.1, Bands): no header and no title; at its end, past its inner edge (over none of its
 * content; in room of its own at the band's end where another band lies there: `chromeInside`), its fold and, when its
 * menu has rows, its menu (⋯), their tips naming the band; shown while the pointer is over the band or on its way to
 * them (`hoverOrFocus`), or the focus in it (`data-shown`; the keys reach them in the tab order).
 */
function BandEnd(props: {
  shell: ShellModel;
  ref: ViewRef;
  box: ReadonlyState<BandBox | undefined>;
  shown: ReadonlyState<boolean>;
}) {
  const { shell, ref, box } = props;
  const t = shell.labels;
  const title = shell.paneTitle(ref);
  const edge = derive(box, (b) => b?.edge ?? 'top');
  // ⋯ only while its menu has rows (Fold is the button beside it, never in the menu)
  const hasMenu = derive([shell.layout, shell.views, shell.absent], () => bandMenu(shell, ref).length > 0);
  // past its inner edge, or in room of its own at the band's end where another band lies there
  const end = shell.view(ref)?.band?.end ?? 0;
  const inside = derive([box, shell.bands.geometry], (b, g) => !!b && chromeInside(g.boxes, b, end));
  const el = (
    <div class={classes.end} data-band-end="" data-inside={inside}>
      <span
        data-band-menu=""
        hidden={derive(hasMenu, (m) => !m)}
        ref={(e: HTMLElement) => e.firstElementChild?.setAttribute('aria-haspopup', 'menu')}
      >
        <Button
          variant="ghost"
          size="sm"
          icon={<Icon name="ellipsis" />}
          title={derive(title, (x) => t.layoutMenu(x))}
          onClick={(e: MouseEvent) => {
            const button = e.currentTarget as HTMLElement;
            openBandMenu(shell, ref, button, { below: button });
          }}
        />
      </span>
      <span data-band-fold="fold">
        <Show when={edge}>
          {(e) => (
            <Button
              variant="ghost"
              size="sm"
              icon={<Icon name={foldIconOf(e)} />}
              title={derive(title, (x) => t.foldBand(x))}
              onClick={() => shell.bands.fold(ref, true, P)}
            />
          )}
        </Show>
      </span>
    </div>
  ) as HTMLElement;
  bind(props.shown, (on) => setAttr(el, 'data-shown', on));
  return el;
}

/**
 * A band's header (shell §2.1, A band's header): one 28 px line, the view's icon and name, its words, its own controls;
 * at its end the edge's bands as one menu (every band that may lie there, ticked while open; a row opens or folds it),
 * its fold (to this line, the body away) and its close (hidden in place; the focus to the edge's next header, else the
 * main area).
 */
function BandHead(props: {
  shell: ShellModel;
  ref: ViewRef;
  header: BandHeader;
  box: ReadonlyState<BandBox | undefined>;
}) {
  const { shell, ref, header, box } = props;
  const t = shell.labels;
  const def = shell.view(ref);
  const title = shell.paneTitle(ref);
  const edge = derive(box, (b) => b?.edge ?? 'top');
  const folded = derive(box, (b) => !!b?.folded);
  const close = (from: Element) => {
    // the next header in the edge's stack, else the previous, else the main area
    const root = from.getRootNode() as ParentNode;
    const stack = shell.bands.list
      .filter((b) => b.edge === edge.value && shell.shows(b.views[0]))
      .map((b) => b.views[0]);
    const at = stack.indexOf(ref);
    const order = [...stack.slice(at + 1), ...stack.slice(0, at).reverse()];
    const head = (r: ViewRef) =>
      root.querySelector<HTMLElement>(`[data-band="${CSS.escape(r)}"] [data-band-edges] button`);
    (order.map(head).find((x) => !!x) ?? from.closest<HTMLElement>('[data-msui-shell-main]'))?.focus({
      preventScroll: true,
    });
    shell.close(ref, P);
  };
  return (
    <div class={classes.header} data-band-header="">
      <Icon name={def?.icon ?? 'panel-top'} />
      {/* its words go before its name is cut */}
      <CutLine class={classes.words}>
        <CutText text={title} part />
        {header.subtitle === undefined ? null : <CutText text={header.subtitle} trails part data-band-subtitle="" />}
      </CutLine>
      {header.controls ? <span data-band-controls="">{header.controls()}</span> : null}
      <Show when={edge}>
        {(e) => (
          <span data-band-head-end="">
            <span
              data-band-edges=""
              ref={(x: HTMLElement) => x.firstElementChild?.setAttribute('aria-haspopup', 'menu')}
            >
              <Button
                variant="ghost"
                size="sm"
                icon={<Icon name={EdgeIcons[e]} />}
                title={t.bandsAt(e)}
                onClick={(ev: MouseEvent) => {
                  openMenu({ below: ev.currentTarget as HTMLElement }, edgeMenu(shell, e));
                }}
              />
            </span>
            <span data-band-fold="header">
              <Button
                variant="ghost"
                size="sm"
                icon={<Icon name={foldIconOf(e)} />}
                title={derive([title, folded], (x, f) => (f ? t.unfoldBand(x) : t.foldBand(x)))}
                aria-expanded={derive(folded, (f) => !f)}
                onClick={() => shell.bands.fold(ref, !folded.value, P)}
              />
            </span>
            {def?.removable === false ? null : (
              <span data-band-close="">
                <Button
                  variant="ghost"
                  size="sm"
                  icon={<Icon name="x" />}
                  title={derive(title, (x) => t.close(x))}
                  onClick={(ev: MouseEvent) => close(ev.currentTarget as Element)}
                />
              </span>
            )}
          </span>
        )}
      </Show>
    </div>
  );
}

/** Why the person may not lay `ref` along `edge` (its placements' words with that part, shell §2.2, else the edge's). */
function edgeRefusal(shell: ShellModel, ref: ViewRef, edge: Side): string | undefined {
  if (shell.hasPart('placements')) return shell.placements.refusal(ref, 'band', edge);
  const def = shell.view(ref);
  return def && offEdge(def, edge, shell.labels);
}

/** The person lays `ref` along `edge`: a placement where the shell has them (its last one then), else a move. */
function toEdge(shell: ShellModel, ref: ViewRef, edge: Side): void {
  if (shell.hasPart('placements')) shell.place(ref, 'band', edge, P);
  else shell.move(ref, { kind: 'band', edge }, P);
}

/**
 * An edge's bands (shell §2.1, A band's header): every view that may lie there as a band (a band there now, shown,
 * folded or hidden, or a view whose home is a band and that may take that edge), ticked while open; a row opens it
 * (its fold undone, a hidden one shown, another placed there) or folds it.
 */
export function edgeMenu(shell: ShellModel, edge: Side): MenuItem[] {
  const l = shell.layout.value;
  const here = bandsOf(l)
    .filter((b) => b.edge === edge)
    .map((b) => b.views[0]);
  for (const def of shell.views.value.values()) {
    if (def.home !== 'band' || here.includes(def.id) || bandOf(l, def.id)) continue;
    if ((def.placements?.edges ?? DefaultBandEdges).includes(edge)) here.push(def.id);
  }
  return here.flatMap((ref) => {
    const def = shell.view(ref);
    if (!def || shell.absent.value.has(def.id)) return [];
    const band = bandOf(l, ref);
    const open = !!band && !band.folded && shell.shows(ref);
    return [
      {
        id: `band-open:${ref}`,
        label: shell.paneTitle(ref).value,
        icon: def.icon,
        on: open,
        run: () => {
          if (open) return shell.bands.fold(ref, true, P);
          if (!band) return toEdge(shell, ref, edge);
          // shown and unfolded in one undo step
          shell.act(P, () => {
            if (!shell.shows(ref)) shell.show(def.id, P);
            if (shell.bands.of(ref)?.folded) shell.bands.fold(ref, false, P);
          });
        },
      },
    ];
  });
}

/** How long a band's end chrome waits for a pointer on its way to it, at most. */
export const BandChromeLingerMs = 800;

/** How near its end chrome the pointer leaves a band when it is on its way there (px). */
const ChromeReach = 96;

/**
 * Whether the pointer is over `band` or the focus in it: its end's chrome shows. It waits (`BandChromeLingerMs`) for a
 * pointer that left across the band's inner edge near it, only while that comes nearer, and for a finger, which has no
 * way there; so a press past the band never lands on a button the pointer did not go to.
 */
function hoverOrFocus(band: HTMLElement, edge: () => Side | undefined): ReadonlyState<boolean> {
  const shown = new State(false);
  let over = false;
  let focused = false;
  let stay = () => {};
  onCleanup(() => stay());
  const show = () => shown.set(over || focused);
  const leave = () => {
    stay();
    over = false;
    show();
  };
  on(band, 'pointerenter', () => {
    stay();
    over = true;
    show();
  });
  on<PointerEvent>(band, 'pointerleave', (e) => {
    stay();
    const doc = band.ownerDocument;
    const mouse = e.pointerType !== 'touch';
    const end = band.querySelector('[data-band-end]')?.getBoundingClientRect();
    const far = (p: PointerEvent) =>
      end
        ? Math.hypot(
            Math.max(end.left - p.clientX, 0, p.clientX - end.right),
            Math.max(end.top - p.clientY, 0, p.clientY - end.bottom),
          )
        : Infinity;
    let least = far(e);
    if (mouse && (least > ChromeReach || !pastInner(band.getBoundingClientRect(), edge(), e))) return leave();
    const move = (p: PointerEvent) => {
      const d = far(p);
      // (a pixel or two is a hand's shake)
      if (d > least + 2) leave();
      else least = Math.min(least, d);
    };
    if (mouse) {
      doc.addEventListener('pointermove', move);
      doc.addEventListener('pointerdown', leave, true);
    }
    const timer = DomHost.setTimeout(leave, BandChromeLingerMs);
    stay = () => {
      stay = () => {};
      DomHost.clearTimeout(timer);
      doc.removeEventListener('pointermove', move);
      doc.removeEventListener('pointerdown', leave, true);
    };
  });
  on(band, 'focusin', () => {
    focused = true;
    show();
  });
  on<FocusEvent>(band, 'focusout', (e) => {
    focused = band.contains(e.relatedTarget as Node | null);
    show();
  });
  return shown;
}

/** Whether a point is past a band's inner edge (its box on the screen, a pixel's rounding allowed). */
function pastInner(r: DOMRect, edge: Side | undefined, p: { clientX: number; clientY: number }): boolean {
  if (edge === 'top') return p.clientY >= r.bottom - 1;
  if (edge === 'bottom') return p.clientY <= r.top + 1;
  if (edge === 'left') return p.clientX >= r.right - 1;
  return edge === 'right' && p.clientX <= r.left + 1;
}

/** How a band grows along its axis as the pointer moves: away from its edge (+1 at the top and left, -1 else). */
const growth = (edge: Side) => (edge === 'top' || edge === 'left' ? 1 : -1);

/**
 * A band's inner edge (shell §2.1, Bands): a drag sets a size the person keeps (a layout write a frame at most, the
 * gesture one undo step), the arrows by 16 px (64 with Shift), a double-click fits it to its content again.
 */
function BandResize(props: { shell: ShellModel; ref: ViewRef; box: ReadonlyState<BandBox | undefined> }) {
  const { shell, ref, box } = props;
  const t = shell.labels;
  const el = (
    <div
      class={classes.resize}
      data-band-resize=""
      role="separator"
      tabIndex={0}
      aria-label={derive(shell.paneTitle(ref), (title) => t.resizeBand(title))}
    />
  ) as HTMLElement;
  watch([box], () => {
    const b = box.value;
    setAttr(el, 'hidden', !b);
    if (!b) return;
    setAttr(el, 'aria-valuemin', String(shell.bands.minOf(ref)));
    setAttr(el, 'aria-orientation', across(b.edge) ? 'horizontal' : 'vertical');
    setAttr(el, 'aria-valuenow', String(b.size));
    setAttr(el, 'aria-valuemax', String(shell.bands.capOf(ref)));
  });
  const next = frameState(0);
  watch([next], () => {
    if (next.value > 0) shell.bands.setSize(ref, next.value, { by: 'person' });
  });
  on<KeyboardEvent>(el, 'keydown', (e) => {
    const b = box.value;
    if (!b) return;
    const keys = across(b.edge) ? ['ArrowUp', 'ArrowDown'] : ['ArrowLeft', 'ArrowRight'];
    const i = keys.indexOf(e.key);
    if (i < 0) return;
    e.preventDefault();
    const step = (e.shiftKey ? 64 : 16) * (i === 0 ? -1 : 1) * growth(b.edge);
    shell.bands.setSize(ref, b.size + step, { by: 'person' });
  });
  on(el, 'dblclick', () => shell.bands.fit(ref, { by: 'person' }));
  // the drag is one act of the person's: one undo step, at its end (docking L2)
  let act: (() => void) | undefined;
  onCleanup(() => act?.());
  drag(el, {
    start: (e) => {
      const b = box.value;
      if (!b) return undefined;
      e.preventDefault();
      act = shell.layoutStep();
      el.setAttribute('data-dragging', '');
      return {
        from: across(b.edge) ? e.clientY : e.clientX,
        size: b.size,
        sign: growth(b.edge),
        across: across(b.edge),
      };
    },
    move: (e, s) => next.offer(s.size + ((s.across ? e.clientY : e.clientX) - s.from) * s.sign),
    end: (_s, how) => {
      el.removeAttribute('data-dragging');
      // the size at its end written now (the frame lane would a frame later), then the step taken
      if (how === 'up' && next.latest > 0) shell.bands.setSize(ref, next.latest, { by: 'person' });
      act?.();
      act = undefined;
    },
  });
  return el;
}

function sameBox(a: BandBox | undefined, b: BandBox | undefined): boolean {
  if (a === b) return true;
  if (!a || !b) return false;
  const r = a.rect;
  const t = b.rect;
  return (
    a.mode === b.mode &&
    a.edge === b.edge &&
    a.size === b.size &&
    a.content === b.content &&
    r.x === t.x &&
    r.y === t.y &&
    r.width === t.width &&
    r.height === t.height
  );
}

/**
 * The region's box on the main area (shell §2.1, Bands): what the pushing bands take of each edge
 * (`--msui-shell-push-*`), so the region's tree (the content and the panes beside it) ends where they begin.
 */
export function followBands(shell: ShellModel, main: HTMLElement): void {
  // The content's own box ends at the pushing bands' inner edges (shell §2.1, Bands): in `beside` the content's pane is
  // that box, so the pushing insets; in `over` the content fills the main area, so the inner edges from its edges.
  const over = shell.docking === 'over';
  const push = derive(
    [shell.bands.geometry, shell.area],
    (g, a) => (g === NoBands ? NoBands.push : over ? pushFromMain(g, a) : g.push),
    (x, y) => x.top === y.top && x.right === y.right && x.bottom === y.bottom && x.left === y.left,
  );
  bind(push, (p) => {
    setStyle(main, '--msui-shell-push-top', `${p.top}px`);
    setStyle(main, '--msui-shell-push-right', `${p.right}px`);
    setStyle(main, '--msui-shell-push-bottom', `${p.bottom}px`);
    setStyle(main, '--msui-shell-push-left', `${p.left}px`);
  });
}

/** The pushing bands' inner edges from the main area's edges (`over`: the content fills the main area). */
function pushFromMain(g: BandGeometry, area: { width: number; height: number }) {
  const width = area.width > 0 ? area.width : UnmeasuredArea.width;
  const height = area.height > 0 ? area.height : UnmeasuredArea.height;
  let top = 0;
  let right = 0;
  let bottom = 0;
  let left = 0;
  for (const b of g.boxes) {
    if (b.mode !== 'push') continue;
    const r = b.rect;
    if (b.edge === 'top') top = Math.max(top, r.y + r.height);
    else if (b.edge === 'bottom') bottom = Math.max(bottom, height - r.y);
    else if (b.edge === 'left') left = Math.max(left, r.x + r.width);
    else right = Math.max(right, width - r.x);
  }
  return { top, right, bottom, left };
}

/** The bands' part drawn (shell §2.2): over the content, whose box ends where the pushing ones begin. */
export const bandsView: PartView = {
  content: ({ shell, bodies, main, props }) => {
    followBands(shell, main);
    return <BandsLayer shell={shell} bodies={bodies} parts={props.bandCorner} />;
  },
};
