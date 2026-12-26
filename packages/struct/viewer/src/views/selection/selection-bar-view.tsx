/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection's chrome on the stage (viewer › Selection › Bar, Tools, Menus): the selection bar in the stage's
// bottom-row slot `selection`, the active tool's chip over the canvas (`ToolChip` in the stage's overlays), the tools
// that draw on it (`tools`: Clipping's Draw, `clip-draw.tsx`), and the canvas's menus (`stage-menus.ts`) where they are
// asked for; the bar's ⋯ menu is its own (uncut). All state is `SelectionBarModel`'s.

import { derive } from '@molstar/core/reactive';
import { type ActionSource, actionNow } from '@molstar/ui/components/action/action';
import { openRouteMenu } from '@molstar/ui/components/context-menu/menu-routes';
import { ContextMenus } from '@molstar/ui/components/context-menu/routes';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { type Child, deepActiveElement, onCleanup, Show } from '@molstar/ui/dom';
import { SelectionBar } from '@molstar/ui/status/selection-bar';
import type { SelectionAction } from '@molstar/ui/status/selection-summary';
import { StatusPill } from '@molstar/ui/status/status-line';
import { attachCanvasMenus, type CanvasMenus } from './canvas-menus.js';
import { clipDrawTool } from './clip-draw.js';
import { ToolChip } from '@molstar/ui/stage/stage';
import { stageCanvas } from '@molstar/ui/stage/stage-canvas';
import { type StageTools, stageTools } from '@molstar/ui/stage/stage-tools';
import { framePiece } from '../../frame.js';
import type { StructViewer } from '../../viewer.js';
import { SelectionBarModel } from './selection-bar.js';
import { type StageMenuTarget, stageMenus } from './stage-menus.js';
import { viewerMenuHost } from './viewer-menus.js';
import { toolOf } from './tool-of.js';

interface BarProps {
  model: SelectionBarModel;
  /** Reads its rows that name a command: the plugin's commands. */
  source: ActionSource;
  canvas: () => HTMLElement | null | undefined;
}

/** What ⋯'s menu is about: the selection itself. */
const BarTarget = { kind: 'selection' } as const;

/**
 * The bar (ui's `SelectionBar`, status §2; GATE 2, question 2): the selection's words with its count (a press focuses
 * it), its ✕ right after them, Color, Show as and Hide as labelled buttons (greyed with why over other kinds only, the
 * sentence saying what they act on beside them their accessible description and tip), ⋯ for the selection's menu (above
 * the bar, uncut). A toolbar: one Tab stop, arrows between its buttons. Made once: its actions keyed by id, its words
 * followed in place, so a new pick keeps the focus. No Narrow to: no command narrows the selection to a kind.
 */
function Bar(props: BarProps) {
  const { model } = props;
  const summary = model.summary;
  // ⋯'s menu, the bar's own rows (`menu`), never cut under More… (the canvas's menus are: `stageMenus`); a route, so
  // it is the one route menu open
  const barMenus = new ContextMenus<typeof BarTarget>({
    source: props.source,
    kindOf: (t) => t.kind,
    mostRows: Number.POSITIVE_INFINITY,
  });
  barMenus.route('selection', { rows: () => model.menu() });
  const label = derive(model.state, (s) => (s?.kind === 'bar' ? s.label : ''));
  // how many are selected (the bar's hidden at 0): the atoms and the other kinds' nodes
  const count = derive(summary, (v) => (v.empty ? 0 : Math.max(1, v.count.atoms + v.nodes.length)));
  // what reads atoms: greyed with why over other kinds only, its tip saying what it acts on beside them
  // its words' press is Focus's (viewer › Composition, Pieces): a host's in its place, none where it is left out
  const wordsPress = model.wordsPress;
  const presses = model.presses();
  onCleanup(() => presses.stop());
  const actions = derive([model.atoms, presses.state], (a, { buttons }): readonly SelectionAction[] => {
    const item = (id: string, icon: IconName, title: string, run: () => void): SelectionAction => ({
      id,
      label: title,
      icon,
      // the mode reads no atoms
      ...(a.uses && id !== 'mode' ? { hint: `${title} ${a.uses}` } : {}),
      ...(a.disabled && id !== 'mode' ? { reason: a.disabled } : {}),
      run,
    });
    return buttons.flatMap((b) => {
      const now = actionNow(b, props.source);
      // a command's button shows its run at work (ui's action §2)
      if (now && b.command && !a.disabled) {
        const { id, label, icon, command, values } = b;
        return [{ id, label, icon, command, values, ...(a.uses ? { hint: `${now.label} ${a.uses}` } : {}) }];
      }
      return now ? [item(b.id, (now.icon as IconName) ?? 'circle', now.label, () => now.run?.())] : [];
    });
  });
  return (
    <SelectionBar
      count={count}
      label={label}
      focus={wordsPress ? () => presses.state.value.focus?.run?.() : undefined}
      labels={wordsPress?.label ? { focus: wordsPress.label } : undefined}
      clear={() => void model.clear()}
      actions={actions}
      source={props.source}
      // it lies in the stage's bottom row
      menuSide="above"
      // its menu over ⋯ in the stage's bottom row (`side`), the first row ringed from the keyboard (status §2)
      onMore={(anchor, { side, keyboard }) =>
        void openRouteMenu(barMenus, BarTarget, side === 'above' ? { above: anchor } : { below: anchor }, { keyboard })
      }
      // its ✕ emptied it while it held the focus: the focus to the canvas
      returnFocus={props.canvas}
    />
  );
}

/** The bar's slot: the bar while something is selected, Restore in its place after a clear. */
export function BarSlot(props: BarProps) {
  const { model } = props;
  let slot: HTMLElement | undefined;
  // Restore's ✕ with the focus in the toast: the focus to the canvas (as the bar's ✕ gives it), not lost on the body
  const dismiss = () => {
    const doc = slot?.ownerDocument;
    const had = !!slot && !!doc && slot.contains(deepActiveElement(doc) ?? null);
    model.dismissRestore();
    if (had) props.canvas()?.focus({ preventScroll: true });
  };
  return (
    <div data-selection-bar="" ref={(el: HTMLElement) => (slot = el)}>
      <Show when={derive(model.state, (s) => s?.kind)}>
        {(kind) =>
          kind === 'bar' ? (
            <Bar {...props} />
          ) : (
            // a clear's Restore: a toast (ui's StatusPill), its action a button, its time a ring around it held on hover
            // and focus; its ✕ after Restore ("Dismiss", status §1), a press elsewhere on it doing nothing
            <StatusPill
              icon={<Icon name="mouse-pointer-click" />}
              text="Selection cleared"
              actions={[{ label: 'Restore', icon: 'undo-2', run: () => void model.restore() }]}
              countdown={model.restoreMs}
              onHold={(on) => model.holdRestore(on)}
              onDismiss={dismiss}
            />
          )
        }
      </Show>
    </div>
  );
}

export interface SelectionChrome {
  /** The stage's menus by kind (`stage-menus.ts`); none without the selection feature. */
  readonly menus: ContextMenus<StageMenuTarget> | undefined;
  /** The stage's bottom-row slot `selection` (the bar). */
  readonly row: Readonly<Record<string, () => Child>>;
  /** Over the canvas: the active tool's chip (`ToolChip`, the stage's overlays). */
  overlay(): Child;
  /** The tools that take the canvas's press while they are on (ui stage §3.4): Clipping's Draw. */
  readonly tools: StageTools | undefined;
  /** The canvas's menus: its right click, a press held on touch, the menu key (attached once: a new canvas moves it). */
  attach(canvas: HTMLElement): void;
  /** Whether the canvas's click now is the release of a press held for a menu: taken once. */
  takeHeldClick(): boolean;
  /** A tool is on: the viewer's Escape ladder's `tool` rung is active (viewer › Selection › Tools). */
  toolOn(): boolean;
  /** The `tool` rung: `tool.escape` (a drag in progress cancelled first, the tool ended on a second). */
  endTool(): void;
  dispose(): void;
}

/** The selection's chrome on a viewer's stage; none without the selection feature (the minimal plugin). */
export function selectionChrome(viewer: StructViewer): SelectionChrome {
  const { plugin, stage } = viewer;
  const { pieces } = viewer.places;
  if (!('selection' in plugin.models))
    return {
      menus: undefined,
      row: {},
      overlay: () => null,
      tools: undefined,
      attach() {},
      takeHeldClick: () => false,
      toolOn: () => false,
      endTool() {},
      dispose() {},
    };
  const host = viewerMenuHost(viewer);
  const model = new SelectionBarModel({
    ...host,
    ...(viewer.spec.restoreMs !== undefined ? { restoreMs: viewer.spec.restoreMs } : {}),
  });
  const bar = 'core.frame.selection-bar';
  const subs = pieces.out(bar) ? [] : [model.state.subscribe((s) => stage.showInRow('selection', s !== undefined))];
  let attached: CanvasMenus | undefined;
  let canvasEl: HTMLElement | undefined;
  const menus = stageMenus(host, model.menus);
  const draw = clipDrawTool({
    plugin,
    run: viewer.run,
    offset: () => {
      const canvas = canvasEl?.getBoundingClientRect();
      const stage = canvasEl?.closest('[data-msui-stage]')?.getBoundingClientRect();
      return canvas && stage ? [canvas.left - stage.left, canvas.top - stage.top] : [0, 0];
    },
  });
  return {
    menus,
    row: {
      selection: () =>
        framePiece(viewer, bar, model, () => (
          // the canvas's box takes the focus (the stage's focusable group around the canvas host's element)
          <BarSlot
            model={model}
            source={plugin.commands}
            canvas={() => (canvasEl && stageCanvas(canvasEl)) ?? canvasEl}
          />
        )),
    },
    overlay: () => (
      <ToolChip tool={model.tool} onDone={() => void model.endTool()} onMode={(v) => void model.toolMode(v)} />
    ),
    tools: stageTools({ tool: derive(toolOf(plugin), (t) => (t?.id === draw.id ? draw : undefined)) }),
    toolOn: () => !!toolOf(plugin).value,
    endTool() {
      // a drag in progress is cancelled first (the tool's `escape`), the tool ends on a second
      void viewer.run('tool.escape');
    },
    attach(canvas) {
      attached?.dispose();
      canvasEl = canvas;
      attached = attachCanvasMenus(canvas, host, { menus, focus: () => stageCanvas(canvas) ?? canvas });
    },
    takeHeldClick: () => attached?.takeClick() ?? false,
    dispose() {
      attached?.dispose();
      for (const s of subs) s.unsubscribe();
      stage.showInRow('selection', false);
      model.dispose();
    },
  };
}
