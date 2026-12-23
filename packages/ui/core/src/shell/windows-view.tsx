/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, listen, State } from '@molstar/core/reactive';
import { cardSurface } from '../components/card/floating-card.js';
import { dismissable } from '../components/popover/dismiss.js';
import { activity, drag, For, frameState, on, onCleanup, Show, setAttr, watch } from '../dom/index.js';
import { classes } from './_generated/windows.module.css.js';
import { DefaultWindowSize, findGroup, findView, type Rect } from './layout.js';
import { type ShellModel } from './shell-model.js';
import { viewMenu, type WindowAdjust } from './view-menu.js';
import { groupNode, shownState, Tabs } from './dock-tree.js';
import { paneInputs } from './pane-inputs.js';
import { KeptFrame } from './kept-frame.js';
import { closeViews, isRemovable } from './view-helpers.js';
import type { PartView } from './part-view.js';
import { ViewBodies } from './view-bodies.js';

// ---------------------------------------------------------------------------------------------------------------------
// Windows

/** A window moved or resized from the keyboard (shell §3.4): an arrow's step in px, and Shift's larger one. */
export const WindowKeyStep = 8;
export const WindowKeyStepLarge = 32;

export function WindowsLayer(props: { shell: ShellModel; bodies: ViewBodies }) {
  const { shell } = props;
  // In a stable order (by id, not by stacking): a raise must not move a window's node (moving it would drop the focus
  // in it, reload a frame in it); the stacking is each window's `z-index`.
  const ids = derive(
    shell.layout,
    (l) => l.windows.map((w) => w.group.id).sort(),
    (a, b) => a.length === b.length && a.every((x, i) => x === b[i]),
  );
  // Windows there at the first render stay still; one opened later floats in.
  let ready = false;
  queueMicrotask(() => (ready = true));
  // Away while expanded, or under a window's maximized pane: out of the focus order and the pointer's way (hidden by
  // the style while expanded; each frame pauses).
  const away = derive(
    [shell.expanded, shell.maximized, shell.layout],
    (e, m, l) => e || (!!m && !!findView(l, m)?.window),
  );
  return (
    <div class={classes.layer} ref={(el: HTMLElement) => watch([away], () => setAttr(el, 'inert', away.value))}>
      <For each={ids} by={(id) => id}>
        {(id) => <WindowView shell={shell} bodies={props.bodies} id={id} enter={ready} />}
      </For>
    </div>
  );
}

/**
 * A window (shell §3.4), a card (card §1) that is dragged: its header drags it, its right and bottom edges and corner resize it (in the frame lane), kept
 * inside the main area; a press or focus in it brings it to the top. ✕ or Escape (the focused window's) closes its
 * views; a press outside does not. Its menu docks it, moves it into another window, or moves and resizes it from the
 * keyboard (arrows by `WindowKeyStep`, Shift by `WindowKeyStepLarge`, Enter or Escape ends; a hint says so meanwhile).
 */
export function WindowView(props: { shell: ShellModel; bodies: ViewBodies; id: string; enter?: boolean }) {
  const { shell, id } = props;
  // Its rectangle and place in the stack, a new value only when they change (not at another window's move).
  const win = derive(
    shell.layout,
    (l) => l.windows.find((w) => w.group.id === id),
    (a, b) =>
      a === b ||
      (!!a &&
        !!b &&
        a.z === b.z &&
        a.rect.x === b.rect.x &&
        a.rect.y === b.rect.y &&
        a.rect.width === b.rect.width &&
        a.rect.height === b.rect.height),
  );
  const view = derive(
    [
      shownState(
        shell,
        groupNode(shell, (l) => findGroup(l, id)?.group),
      ),
      shell.maximized,
    ],
    (s, maximized) => {
      // Its view maximized (shell §2.1): out over the main area (`MaximizedHost`), its body back here after.
      const out = !!s.active && s.active === maximized;
      return { active: out ? undefined : s.active, views: s.views, key: `${s.active}|${s.views.join(',')}|${out}` };
    },
  );
  const key = derive(view, (v) => v.key);
  const notExpanded = derive(
    [shell.expanded, shell.maximized, shell.layout],
    (e, m, l) => !e && !(m && findView(l, m)?.window),
  );
  const adjusting = new State<WindowAdjust | undefined>(undefined);
  const rect = frameState<Rect | undefined>(undefined);
  watch([rect], () => {
    if (rect.value) shell.setWindowRect(id, rect.value, { by: 'person' });
  });
  // a drag by the title or a grip is one act of the person's: one undo step, at its end (docking L2)
  let step: (() => void) | undefined;
  const endStep = () => {
    step?.();
    step = undefined;
  };
  onCleanup(endStep);
  /** A drag's last rect: written now (its step taken after it), and offered (its pending value the same). */
  const release = (r: Rect) => {
    rect.offer(r);
    shell.setWindowRect(id, r, { by: 'person' });
  };
  const el = (
    <div
      class={`${cardSurface} ${classes.window}`}
      role="dialog"
      aria-modal="false"
      data-window={id}
      data-tip-edge=""
      data-msui-region=""
      data-enter={props.enter ? '' : undefined}
    />
  ) as HTMLElement;
  watch([win, adjusting], () => {
    const w = win.value;
    if (!w) return;
    el.style.left = `${w.rect.x}px`;
    el.style.top = `${w.rect.y}px`;
    el.style.width = `${w.rect.width}px`;
    el.style.height = `${w.rect.height}px`;
    el.style.zIndex = String(w.z);
    setAttr(el, 'data-adjusting', adjusting.value ?? false);
  });
  // Its name, and nothing on screen when none of its views can show (unregistered, flagged off, hidden): not an empty
  // box with no header to close it by.
  // Named by its pane's title, followed as it changes (`setTitle`, shell §2.1).
  let stopTitle: (() => void) | undefined;
  watch([key], () => {
    const active = view.value.active;
    setAttr(el, 'hidden', !active);
    stopTitle?.();
    stopTitle = undefined;
    if (!active) return setAttr(el, 'aria-label', shell.labels.window);
    const title = shell.paneTitle(active);
    setAttr(el, 'aria-label', title.value);
    stopTitle = listen(title, () => setAttr(el, 'aria-label', title.value));
  });
  onCleanup(() => stopTitle?.());
  on(el, 'pointerdown', () => shell.raise(id, { by: 'person' }), { capture: true });
  // A window's view is a pane too (a detached stage): pressed or focused, it is the active one.
  const activate = () => {
    const active = view.value.active;
    if (active) shell.setActivePane(active);
  };
  on(el, 'pointerdown', activate, { capture: true });
  on(el, 'focusin', activate);
  on(el, 'focusin', () => shell.raise(id, { by: 'person' }));
  // Its pane's status (shell §2.1): hovered and focused, fed as the region's are.
  paneInputs(shell, el, () => view.value.active);
  // ✕ or Escape: its views hidden in it (docking L2, one close rule), the person's act
  const closeAll = () => closeViews(shell, findGroup(shell.layout.value, id)?.group.views ?? []);
  dismissable({
    layer: () => el,
    close: (reason) => {
      if (reason === 'escape') {
        if (adjusting.value) adjusting.set(undefined);
        else closeAll();
      }
    },
    outside: false,
    ownsKey: () => false,
    refocus: () => props.bodies.ui.main,
  });
  // A press in the window, or the focus leaving it, ends the adjusting: the arrows are the view's again.
  on(el, 'pointerdown', () => adjusting.set(undefined), { capture: true });
  on<FocusEvent>(el, 'focusout', (e) => {
    if (!(e.relatedTarget instanceof Node && el.contains(e.relatedTarget))) adjusting.set(undefined);
  });
  on<KeyboardEvent>(el, 'keydown', (e) => {
    const how = adjusting.value;
    const w = win.value;
    if (!how || !w) return;
    // keys in a field of the window's views are the field's
    if (
      (e.target as Element | null)?.closest('input, textarea, select, [contenteditable]:not([contenteditable="false"])')
    )
      return;
    if (e.key === 'Enter') {
      e.preventDefault();
      adjusting.set(undefined);
      return;
    }
    const step = e.shiftKey ? WindowKeyStepLarge : WindowKeyStep;
    const d = { ArrowLeft: [-step, 0], ArrowRight: [step, 0], ArrowUp: [0, -step], ArrowDown: [0, step] }[e.key];
    if (!d) return;
    e.preventDefault();
    const r = w.rect;
    shell.setWindowRect(
      id,
      how === 'move'
        ? { ...r, x: r.x + d[0], y: r.y + d[1] }
        : { ...r, width: r.width + d[0], height: r.height + d[1] },
      { by: 'person' },
    );
  });
  const resized = (
    s: { x: number; y: number; r: Rect },
    e: PointerEvent,
    edge?: 'right' | 'bottom' | 'corner',
  ): Rect => ({
    ...s.r,
    width: edge === 'bottom' ? s.r.width : s.r.width + e.clientX - s.x,
    height: edge === 'right' ? s.r.height : s.r.height + e.clientY - s.y,
  });
  const grip = (edge: 'right' | 'bottom' | 'corner') => {
    const g = (<div class={classes.grip} data-edge={edge} aria-hidden="true" />) as HTMLElement;
    drag(g, {
      start: (e) => {
        const w = win.value;
        if (!w) return undefined;
        e.preventDefault();
        step = shell.layoutStep();
        return { x: e.clientX, y: e.clientY, r: w.rect };
      },
      move: (e, s) => rect.offer(resized(s, e, edge)),
      end: (s, how, e) => {
        if (how === 'up' && e) release(resized(s, e, edge));
        endStep();
      },
    });
    return g;
  };
  el.append(
    (
      <>
        <Show when={key}>
          {() => {
            const v = view.value;
            if (!v.active) return null;

            const ref = v.active;
            let header!: HTMLElement;
            const frame = (
              <KeptFrame
                shell={shell}
                bodies={props.bodies}
                ref={ref}
                placement="window"
                tabs={
                  v.views.length > 1 ? (
                    <Tabs shell={shell} views={v.views} active={ref} menu={(r) => viewMenu(shell, r)} />
                  ) : undefined
                }
                headerRef={(h) => (header = h)}
                onClose={isRemovable(shell, ref) ? closeAll : undefined}
                menu={() =>
                  viewMenu(shell, ref, {
                    adjust: (how) => {
                      adjusting.set(how);
                      el.focus();
                    },
                    resetPosition: () => {
                      const def = shell.view(ref);
                      const area = shell.area.value;
                      const size = def?.size ?? DefaultWindowSize;
                      shell.setWindowRect(
                        id,
                        {
                          x: Math.max(0, (area.width - size.width) / 2),
                          y: Math.max(0, (area.height - size.height) / 2),
                          ...size,
                        },
                        { by: 'person' },
                      );
                    },
                  })
                }
              />
            );
            drag(header, {
              start: (e) => {
                // A press on a button or a tab in the header is that control's; one the drag took (a window of
                // views that move: it docks on a guide, shell §3.10) is the drag's.
                if (e.defaultPrevented || (e.target as Element).closest('button, [role="tab"], input'))
                  return undefined;
                const w = win.value;
                if (!w) return undefined;
                // Not a text selection.
                e.preventDefault();
                step = shell.layoutStep();
                return { x: e.clientX, y: e.clientY, r: w.rect };
              },
              move: (e, s) => rect.offer({ ...s.r, x: s.r.x + e.clientX - s.x, y: s.r.y + e.clientY - s.y }),
              end: (s, how, e) => {
                if (how === 'up' && e) release({ ...s.r, x: s.r.x + e.clientX - s.x, y: s.r.y + e.clientY - s.y });
                endStep();
              },
            });
            // Away while expanded (shell §3.9): hidden and paused; a window whose view is out (expanded) has dropped it.
            return activity(notExpanded, () => frame) as Node;
          }}
        </Show>
        {/* a live region present before its text changes, so the hint is announced */}
        <div class={classes.hint} role="status" data-adjust-hint="">
          {derive(adjusting, (how) => (how ? shell.labels.adjustHint(how) : ''))}
        </div>
        {grip('right')}
        {grip('bottom')}
        {grip('corner')}
      </>
    ) as Node,
  );
  el.tabIndex = -1;
  return el;
}

/**
 * A window's pane maximized (shell §2.1): its body out of the window, over the main area (the shell's chrome stays),
 * its frame without a header for a stage (a panel keeps its header, its ✕ shows every pane again); back in its window
 * after.
 */
export function MaximizedHost(props: { shell: ShellModel; bodies: ViewBodies }) {
  const { shell, bodies } = props;
  const windowed = derive([shell.maximized, shell.layout], (m, l) => (m && findView(l, m)?.window ? m : undefined));
  return (
    <Show when={windowed}>
      {(ref) => (
        <div
          class={classes.maximized}
          data-maximized-pane={ref}
          ref={(el: HTMLElement) => paneInputs(shell, el, () => ref)}
        >
          <KeptFrame
            shell={shell}
            bodies={bodies}
            ref={ref}
            placement="stage"
            head={shell.view(ref)?.canvas ? 'none' : 'header'}
            onClose={() => shell.maximize(undefined, { by: 'person' })}
          />
        </div>
      )}
    </Show>
  );
}

/**
 * The windows' part drawn (shell §2.2): over the main area in the desktop layout, inert and paused under a page (hidden
 * UI does no work, shell §1); a window's pane maximized over them.
 */
export const windowsView: PartView = {
  main: ({ shell, bodies }) => (
    <>
      <Show when={derive(shell.mode, (m) => m !== 'compact')}>
        {() =>
          activity(
            derive(shell.page, (p) => !p),
            () => <WindowsLayer shell={shell} bodies={bodies} />,
          )
        }
      </Show>
      <MaximizedHost shell={shell} bodies={bodies} />
    </>
  ),
};
