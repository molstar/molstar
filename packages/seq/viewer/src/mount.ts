/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { clientToLocal } from '@molstar/core/util/input/event-offset';
import {
  CanvasBackend,
  type CanvasLike,
  FontCache,
  forcedColorsActive,
  forcedColorTokens,
  readSystemColors,
  ThemeProperties,
  themeTables,
} from '@molstar/seq-viewer/canvas';
import { pressClosedMenu } from '@molstar/ui/components/popover/dismiss';
import { announce } from '@molstar/ui/dom/announce';
import { watchTokens } from '@molstar/ui/styles/theme-change';
import { Announcer } from './announcer.js';
import { BridgeView } from './models/bridge-hooks.js';
import { createDragSession } from './drag-session.js';
import { isViewEvent } from './overlay-events.js';
import type { ViewLayout } from '@molstar/seq-core/render';
import type { SeqViewer } from './viewer.js';
import type { BehaviorHandle } from './viewer-spec.js';

// The mounted UI (_spec/behaviors.md "Input"): the canvas stack (the base canvas, the overlay above it and the labels above
// that; only the container takes events) in a focusable container, and the DOM events translated into the viewer's input calls. Chrome beyond the
// canvas is not built in this version: the track labels are the layout's own. Every listener, observer and node it
// adds is taken away by the function it returns.

/** The container is a block as wide as its target; the canvases are as tall as the layout's content. */
export function mountCanvas(viewer: SeqViewer, target: HTMLElement): () => void {
  const doc = target.ownerDocument;
  const container = doc.createElement('div');
  container.tabIndex = 0;
  container.setAttribute('role', 'application');
  container.setAttribute('aria-label', viewer.over ? 'Lens on the sequence' : 'Sequence view');
  Object.assign(container.style, { position: 'relative', width: '100%', outline: 'none', touchAction: 'none' });
  const base = doc.createElement('canvas');
  const overlay = doc.createElement('canvas');
  const labels = doc.createElement('canvas');
  const tip = doc.createElement('canvas');
  Object.assign(base.style, { display: 'block' });
  for (const c of [overlay, labels, tip])
    Object.assign(c.style, { position: 'absolute', left: '0', top: '0', pointerEvents: 'none' });
  container.append(base, overlay, labels, tip);
  target.appendChild(container);
  // the token table: the root's computed style (`theme.source: 'root'`) read before the first frame (and again below,
  // when the theme changes); else the config's. Then the backend: a page whose canvas has no 2D context throws here,
  // before anything listens or observes, so a failed mount leaves nothing behind (_spec/behaviors.md "Input", the mount)
  const fromRoot = viewer.config.theme.source === 'root';
  let fonts: FontCache;
  let backend: CanvasBackend;
  try {
    if (fromRoot) {
      const { shown, own } = themeTables(container);
      viewer.setTokens(shown, own);
    }
    fonts = new FontCache(viewer.tokens.fonts);
    backend = new CanvasBackend(
      base as unknown as CanvasLike,
      overlay as unknown as CanvasLike,
      labels as unknown as CanvasLike,
      {
        fonts,
        fade: viewer.context.renderConfig.fade,
        tip: tip as unknown as CanvasLike,
        clear: viewer.context.renderConfig.ground === 'none',
      },
    );
  } catch (e) {
    container.remove();
    throw e;
  }
  viewer.useBackend(backend);
  const announcer = new Announcer(viewer);
  // said by ui's announcer (its dom §7), from the container: in a modal, heard there; each message a token, so the
  // same words twice are said twice (the announcer writes each as a new node); the rate limit is the model's
  // owned by the mount's life: words waiting when the viewer retires are not said
  const life = { disposed: false };
  const stopSaying = announcer.message.listen((said) => announce(said.text, { from: container, scope: life }));
  // each bridge an ARIA group, its words set when the frame settles (the bridge chunk's: none without a bridge)
  // and each layer whose type summarizes it (an extension's ribbons: `LayerType.summary`)
  // (a lazy chunk: loaded the first time a layer type summarizes, kept to clear the groups after)
  let layerAria: Promise<typeof import('./layer-aria.js')> | undefined;
  const stopBands = viewer.rested.listen(() => {
    BridgeView.parts?.aria(viewer, container);
    if (!layerAria && !summarizes(viewer.frame?.layout)) return;
    layerAria ??= import('./layer-aria.js');
    void layerAria.then((m) => m.setLayerAria(container, viewer.frame?.layout));
  });

  // the tokens read again when the theme around the container changes (a host's own colors and forced colors too), with
  // every other canvas of the page, never for a container out of the page
  const stopTheme = fromRoot
    ? watchTokens(container, ThemeProperties, (values) => {
        const { shown, own } = themeTables(container, values);
        viewer.setTokens(shown, own);
      })
    : undefined;

  const input = viewer.input;
  // the cursor over a window (a rail's grab zone, a ring's window): `grab`, `grabbing` while dragged
  const cursor = () => {
    container.style.cursor = input.cursor ?? '';
  };
  // a drag ends wherever the button is released: the window's own listeners while it runs (drag-session.ts)
  const drag = createDragSession(container, () => {
    input.up();
    cursor();
  });
  // an overlay in the container (the header menu, the parts, the keys panel) owns its events: the pointer over it has left
  // the view (its hover and card go, once), and its presses, clicks, wheel and keys never reach the view
  // (_spec/behaviors.md "Input", Overlays); the release and the losses of the pointer still end the view's drag
  const own = (e: Event) => isViewEvent(container, e);
  let overOverlay = false;
  const local = (e: MouseEvent) => clientToLocal<[number, number]>([0, 0], container, e.clientX, e.clientY);
  const listeners: [string, (e: any) => void, AddEventListenerOptions | undefined][] = [
    [
      'pointermove',
      (e: PointerEvent) => {
        if (!own(e)) {
          if (!overOverlay) {
            overOverlay = true;
            input.leave();
          }
          return;
        }
        overOverlay = false;
        const [x, y] = local(e);
        input.move(x, y, e);
        cursor();
      },
      undefined,
    ],
    ['pointerleave', () => ((overOverlay = false), input.leave()), undefined],
    [
      'pointerdown',
      (e: PointerEvent) => {
        if (!own(e)) return;
        // a mouse's side buttons (3: back, 4: forward) go through the bindings; taken, the page does not go back
        if (e.button === 3 || e.button === 4) {
          const [x, y] = local(e);
          if (input.sideButton(e.button === 3 ? 'back' : 'forward', x, y, e)) e.preventDefault();
          return;
        }
        if (e.button !== 0) return;
        // a release that never arrived: the earlier drag ends before this press begins
        drag.end();
        const [x, y] = local(e);
        if (input.down(x, y, e)) {
          container.setPointerCapture?.(e.pointerId);
          drag.start();
        }
        cursor();
        container.focus({ preventScroll: true });
      },
      undefined,
    ],
    [
      'pointerup',
      (e: PointerEvent) => {
        drag.end();
        input.up();
        cursor();
        if (container.hasPointerCapture?.(e.pointerId)) container.releasePointerCapture(e.pointerId);
      },
      undefined,
    ],
    // the page's own back and forward on a side button's release, once the viewer took it
    [
      'mouseup',
      (e: MouseEvent) => {
        if (!own(e)) return;
        if ((e.button === 3 || e.button === 4) && input.sideButtonTaken(e.button === 3 ? 'back' : 'forward'))
          e.preventDefault();
      },
      undefined,
    ],
    // a drag ends however the pointer is lost: cancelled by the platform, or its capture taken away
    ['pointercancel', () => (drag.end(), input.up()), undefined],
    ['lostpointercapture', () => (drag.end(), input.up()), undefined],
    [
      'wheel',
      (e: WheelEvent) => {
        if (!own(e)) return;
        const [x, y] = local(e);
        if (input.wheel(x, y, e)) e.preventDefault();
      },
      { passive: false },
    ],
    [
      'click',
      (e: MouseEvent) => {
        // a press that closed a menu does nothing else (_spec/behaviors.md "Input")
        if (e.button !== 0 || !own(e) || pressClosedMenu()) return;
        const [x, y] = local(e);
        input.click(x, y, e);
      },
      undefined,
    ],
    [
      'dblclick',
      (e: MouseEvent) => {
        if (!own(e)) return;
        const [x, y] = local(e);
        input.doubleClick(x, y, e);
      },
      undefined,
    ],
    [
      'keydown',
      (e: KeyboardEvent) => {
        if (!own(e)) return;
        if (e.key === ' ') {
          if (!e.repeat) input.setSpace(true);
          // Space is the viewer's while it is a modifier or a tap toggles the cursor's cell: the page does not scroll
          // with it then; else it is the page's
          if (input.spaceIsModifier || viewer.selection.cursor.value) e.preventDefault();
        } else if (input.key(e)) e.preventDefault();
      },
      undefined,
    ],
    ['keyup', (e: KeyboardEvent) => own(e) && e.key === ' ' && input.spaceUp(e), undefined],
    ['blur', () => input.blur(), undefined],
    // a finger held for a lens (`ViewerInput.hold`) opens no menu of the platform's, which would take the touch away
    ['contextmenu', (e: MouseEvent) => own(e) && input.hold.held && e.preventDefault(), undefined],
  ];
  for (const [type, fn, options] of listeners) container.addEventListener(type, fn, options);

  // the width follows the container; the height is the layout's; its least width the layout's (a narrow frame: the
  // plot keeps its floor and the frame scrolls, core's "Render", A narrow frame)
  let observer: ResizeObserver | undefined;
  // (a lens taken out of the page while it shows nothing keeps its width)
  const measure = () => {
    if (container.clientWidth || !viewer.over) viewer.resize(container.clientWidth);
  };
  let least = 0;
  const stopLeast = viewer.drawn.listen(() => {
    const m = viewer.frame?.layout.narrow?.minWidth ?? 0;
    if (m === least) return;
    least = m;
    container.style.minWidth = m > 0 ? `${Math.ceil(m)}px` : '';
  });
  if (typeof ResizeObserver !== 'undefined') {
    observer = new ResizeObserver(measure);
    observer.observe(container);
  }
  measure();

  // the device pixel ratio changes (a window moved to another screen, a zoom): the query for the ratio now holds is
  // listened to once, and made again for the new one
  const win = doc.defaultView;
  let query: MediaQueryList | undefined;
  const onRatio = () => {
    watchRatio();
    viewer.schedule();
  };
  const watchRatio = () => {
    query?.removeEventListener('change', onRatio);
    query = win?.matchMedia?.(`(resolution: ${win.devicePixelRatio}dppx)`);
    query?.addEventListener('change', onRatio);
  };
  watchRatio();

  // the platform's reduced motion: every jump and story step is a cut while it holds (`view.motion: platform`)
  const reduced = win?.matchMedia?.('(prefers-reduced-motion: reduce)');
  const onReduced = () => {
    viewer.reducedMotion = !!reduced?.matches;
  };
  onReduced();
  reduced?.addEventListener?.('change', onReduced);

  // forced colors begin or end (the reader's platform setting) under a configured theme: its table under the system
  // colors, or itself again (the root's own table is read again by its watch)
  const forced = fromRoot ? undefined : win?.matchMedia?.('(forced-colors: active)');
  const configured = viewer.tokens;
  const onForced = () =>
    viewer.setTokens(
      forcedColorsActive(win) ? forcedColorTokens(configured, readSystemColors(container)) : configured,
      configured,
    );
  if (!fromRoot && forcedColorsActive(win)) onForced();
  forced?.addEventListener?.('change', onForced);

  // a web font arrived: what was measured is measured again
  const fontFaces = doc.fonts;
  const onFonts = () => viewer.invalidateText();
  fontFaces?.addEventListener?.('loadingdone', onFonts);

  // the behaviors' parts over the canvas (the hover card's adapter, the keys panel, `BehaviorHandle.attach`): drawn into
  // the container; a behavior the spec does not list adds nothing (and nothing of it is in the bundle)
  const parts: (() => void)[] = [];
  for (const h of viewer.behaviors.values() as Iterable<BehaviorHandle | undefined>) {
    const detach = h?.attach?.(container, viewer);
    if (detach) parts.push(detach);
  }

  viewer.element.set(container);

  return () => {
    viewer.element.set(undefined);
    for (const detach of parts.splice(0)) detach();
    for (const [type, fn, options] of listeners) container.removeEventListener(type, fn, options);
    drag.dispose();
    observer?.disconnect();
    stopTheme?.();
    query?.removeEventListener('change', onRatio);
    reduced?.removeEventListener?.('change', onReduced);
    forced?.removeEventListener?.('change', onForced);
    stopSaying();
    life.disposed = true;
    stopBands();
    stopLeast();
    announcer.dispose();
    fontFaces?.removeEventListener?.('loadingdone', onFonts);
    viewer.useBackend(undefined);
    container.remove();
  };
}

/** Whether a layer of the layout has a type that summarizes it (`LayerType.summary`): what loads the ARIA chunk. */
function summarizes(layout: ViewLayout | undefined): boolean {
  for (const s of layout?.sections ?? []) {
    for (const l of s.sectionLays) if (l.type.summary) return true;
    for (const t of s.tracks) for (const l of t.layers) if (l.type.summary) return true;
  }
  return false;
}
