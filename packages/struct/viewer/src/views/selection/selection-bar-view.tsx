/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection's chrome on the stage (viewer › Selection › Bar, Tools, Menus): the selection bar in the stage's
// bottom-row slot `selection`, the active tool's chip over the canvas (`ToolChip` in the stage's overlays; Clipping's draw
// gesture's layer under it while Draw is armed, `clip-draw-layer.tsx`), and the canvas's right-click or a long press on
// touch: `scene.pick` under the pointer, then the atom menu (its title the target's label), the selection's menu where
// the atom under the pointer is selected, or the canvas menu. The canvas's menus are routes by kind on ui's
// `ContextMenus` (context-menu §3): `atom`, `canvas` and `selection`, each its `SelectionBarModel` rows; the bar's ⋯
// menu is its own (uncut). All state is `SelectionBarModel`'s.

import { derive } from '@molstar/core/reactive';
import { openRouteMenu } from '@molstar/ui/components/context-menu/menu-routes';
import { ContextMenus } from '@molstar/ui/components/context-menu/routes';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import type { CommandItem } from '@molstar/ui/commands/items';
import { type Child, deepActiveElement, longPress, Show } from '@molstar/ui/dom';
import { SelectionBar } from '@molstar/ui/status/selection-bar';
import { StatusPill } from '@molstar/ui/status/status-line';
import { rightClick } from './canvas-menu.js';
import { ClipDrawLayer } from './clip-draw-layer.js';
import { ToolChip } from '@molstar/ui/stage/stage';
import type { ScenePick, StructResult, Target } from '@molstar/struct-plugin';
import { menuRows } from '../../places.js';
import type { StructViewer } from '../../viewer.js';
import { legendsShown } from '../looks/stage-looks.js';
import { SelectionBarModel } from './selection-bar.js';

/** What ⋯'s menu is about: the selection itself. */
const BarTarget = { kind: 'selection' } as const;

/**
 * The bar (ui's `SelectionBar`, status §2; GATE 2, question 2): the selection's words with its count (a press focuses
 * it), its ✕ right after them, Color, Show as and Hide as labelled buttons (greyed with why over other kinds only, the
 * sentence saying what they act on beside them their accessible description and tip), ⋯ for the selection's menu (above
 * the bar, uncut). A toolbar: one Tab stop, arrows between its buttons. Made once: its actions keyed by id, its words
 * followed in place, so a new pick keeps the focus. No Narrow to: no command narrows the selection to a kind.
 */
function Bar(props: { model: SelectionBarModel; root: HTMLElement; canvas: () => HTMLElement | null | undefined }) {
  const { model, root } = props;
  const summary = model.summary;
  // ⋯'s menu, the bar's own rows (`menu`), never cut under More… (the canvas's menus are: `stageMenus`); a route, so
  // it is the one route menu open
  const barMenus = new ContextMenus<typeof BarTarget>({ kindOf: (t) => t.kind, mostRows: Number.POSITIVE_INFINITY });
  barMenus.route('selection', { rows: () => model.menu() });
  const label = derive(model.state, (s) => (s?.kind === 'bar' ? s.label : ''));
  // how many are selected (the bar's hidden at 0): the atoms and the other kinds' nodes
  const count = derive(summary, (v) => (v.empty ? 0 : Math.max(1, v.count.atoms + v.nodes.length)));
  // what reads atoms: greyed with why over other kinds only, its tip saying what it acts on beside them
  const actions = derive(model.atoms, (a): readonly CommandItem[] => {
    const item = (id: string, icon: IconName, title: string, run: () => void): CommandItem => ({
      id,
      label: title,
      icon,
      ...(a.uses ? { hint: `${title} ${a.uses}` } : {}),
      ...(a.disabled ? { disabled: a.disabled } : {}),
      run,
    });
    return [
      item('color', 'palette', 'Color', () => void model.color()),
      item('show-as', 'shapes', 'Show as', () => void model.showAs()),
      item('hide', 'eye-off', 'Hide', () => void model.hide()),
    ];
  });
  return (
    <SelectionBar
      count={count}
      label={label}
      focus={() => void model.focus()}
      clear={() => void model.clear()}
      actions={actions}
      // it lies in the stage's bottom row
      menuSide="above"
      // its menu over ⋯ in the stage's bottom row (`side`), the first row ringed from the keyboard (status §2)
      onMore={(anchor, { side, keyboard }) =>
        void openRouteMenu(root, barMenus, BarTarget, side === 'above' ? { above: anchor } : { below: anchor }, {
          keyboard,
        })
      }
      // its ✕ emptied it while it held the focus: the focus to the canvas
      returnFocus={props.canvas}
    />
  );
}

/** The bar's slot: the bar while something is selected, Restore in its place after a clear. */
function BarSlot(props: { model: SelectionBarModel; root: HTMLElement; canvas: () => HTMLElement | null | undefined }) {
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

/** The thing a canvas menu opened on: the pick, its label, the atom under the pointer (Measure from here, `holds`). */
export interface StageThing {
  readonly kind: 'atom';
  readonly target: Target;
  readonly label: string;
  readonly atom?: Target;
}

/**
 * What a stage menu is about (viewer › Selection › Menus): a thing on the canvas, the canvas itself, or the selection
 * the thing is in (`on`: the step one up from the thing's own menu).
 */
export type StageMenuTarget =
  | StageThing
  | { readonly kind: 'canvas' }
  | { readonly kind: 'selection'; readonly on?: StageThing };

const CanvasTarget: StageMenuTarget = { kind: 'canvas' };

/** The thing a selection's menu opened on: the pick itself (opened on it), or the one it widened from. */
const thingOf = (t: StageMenuTarget): StageThing | undefined =>
  t.kind === 'atom' ? t : t.kind === 'selection' ? t.on : undefined;

/** A pick's label in the narrow button's words: its first part ("GLU 12" of "GLU 12 | A"). */
const shortLabel = (label: string) => label.split(' | ')[0] || label;

/**
 * The canvas's menus by kind (context-menu §3): the atom menu titled by its label, the canvas menu, the selection's
 * menu, at most nine rows each, the rest under More… (the default cut: GATE 2, question 4). A right-click where the atom
 * under the pointer is in the selection (`inSelection`: `SelectionBarModel.holds` of `atom`) opens the selection's menu,
 * titled in the bar's words, its rows on the set (`selectionMenu`); its path is [the selection, the thing], so the title
 * row's narrow (Alt+↓) opens the thing's own atom menu at the same point, and its widen (Alt+↑) comes back. The bar's
 * ⋯ menu is not one of these (uncut: `Bar`).
 */
export function stageMenus(model: SelectionBarModel, copy?: (text: string) => void): ContextMenus<StageMenuTarget> {
  const menus = new ContextMenus<StageMenuTarget>({
    kindOf: (t) => t.kind,
    inSelection: (t) => t.kind === 'atom' && t.atom !== undefined && model.holds(t.atom),
    selectionKind: 'selection',
  });
  menus.route('atom', {
    rows: (t) =>
      t.kind === 'atom'
        ? model.atomMenu(t.target, { ...(t.atom ? { atom: t.atom } : {}), ...(copy ? { copy } : {}) })
        : [],
    title: (t) => (t.kind === 'atom' ? t.label : undefined),
  });
  menus.route('canvas', { rows: () => model.canvasMenu() });
  menus.route('selection', {
    rows: (t) => (thingOf(t) ? model.selectionMenu() : model.menu()),
    title: (t) => (thingOf(t) ? model.label : undefined),
    steps: (t) => {
      const thing = thingOf(t);
      if (!thing) return undefined;
      const selection = model.label;
      return {
        steps: [
          { level: selection, id: 'selection', label: selection },
          { level: shortLabel(thing.label), id: 'thing', label: thing.label },
        ],
        at: 0,
        target: (_step, i) => (i === 0 ? { kind: 'selection', on: thing } : thing),
      };
    },
  });
  return menus;
}

export interface SelectionChrome {
  /** The stage's menus by kind (`atom`, `canvas`, `selection`); none without the selection feature. */
  readonly menus: ContextMenus<StageMenuTarget> | undefined;
  /** The stage's bottom-row slot `selection` (the bar). */
  readonly row: Readonly<Record<string, () => Child>>;
  /** Over the canvas: the active tool's chip (`ToolChip`, the stage's overlays). */
  overlay(): Child;
  /** The canvas's right-click: the atom menu or the canvas menu (attached once: a new canvas moves it). */
  attach(canvas: HTMLElement): void;
  /** A tool is on: the viewer's Escape ladder's `tool` rung is active (viewer › Selection › Tools). */
  toolOn(): boolean;
  /** The `tool` rung: `tool.escape` (a drag in progress cancelled first, the tool ended on a second). */
  endTool(): void;
  /** The viewer's own key (M: `tool.set` of the measure tool at its last kind, outside a text field). */
  key(e: KeyboardEvent): boolean;
  dispose(): void;
}

/** The key went to a text field (a name, a search): its own. */
function inTextField(e: KeyboardEvent): boolean {
  const t = (e.composedPath()[0] ?? e.target) as HTMLElement | null;
  if (!t || typeof t.tagName !== 'string') return false;
  return (
    t.isContentEditable ||
    t.tagName === 'TEXTAREA' ||
    (t.tagName === 'INPUT' && !/^(checkbox|radio|range|button)$/.test((t as HTMLInputElement).type))
  );
}

interface Untyped {
  run(id: string, args: object): Promise<StructResult>;
}

/** The selection's chrome on a viewer's stage; none without the selection feature (the minimal plugin). */
export function selectionChrome(viewer: StructViewer): SelectionChrome {
  const { plugin, stage } = viewer;
  if (!('selection' in plugin.models))
    return {
      menus: undefined,
      row: {},
      overlay: () => null,
      attach() {},
      toolOn: () => false,
      endTool() {},
      key: () => false,
      dispose() {},
    };
  const model = new SelectionBarModel({
    plugin,
    run: viewer.run,
    legends: legendsShown(plugin, viewer.spec.legends),
    rows: (place, target) => menuRows(viewer, place, { target }),
    ...(viewer.spec.restoreMs !== undefined ? { restoreMs: viewer.spec.restoreMs } : {}),
  });
  const subs = [model.state.subscribe((s) => stage.showInRow('selection', s !== undefined))];
  let detach = () => {};
  let canvasEl: HTMLElement | undefined;
  /** What is under a point of the canvas (CSS px from its top-left), at a level: `scene.pick`, a read. */
  const pick = async (point: readonly [number, number], granularity?: string) => {
    if (!plugin.commands.get('scene.pick') || plugin.views.value.length === 0) return null;
    const r = await (plugin.commands as unknown as Untyped).run('scene.pick', {
      point,
      ...(granularity ? { granularity } : {}),
    });
    return r.ok ? ((r.value as ScenePick | null) ?? null) : null;
  };
  const copy =
    typeof navigator !== 'undefined' && navigator.clipboard
      ? (text: string) => void navigator.clipboard.writeText(text).catch(() => undefined)
      : undefined;
  const menus = stageMenus(model, copy);
  return {
    menus,
    row: {
      selection: () => (
        // the canvas's box takes the focus (the stage's focusable group around the canvas host's element)
        <BarSlot
          model={model}
          root={viewer.root}
          canvas={() => canvasEl?.closest<HTMLElement>('[data-msui-stage-canvas]') ?? canvasEl}
        />
      ),
    },
    overlay: () => (
      <>
        {/* Clipping's draw gesture: a layer over the canvas while Draw is armed, under the tool's chip */}
        <ClipDrawLayer host={{ plugin, run: viewer.run, canvas: () => canvasEl }} />
        <ToolChip tool={model.tool} onDone={() => void model.endTool()} onMode={(v) => void model.toolMode(v)} />
      </>
    ),
    toolOn: () => !!plugin.models.tool.value,
    endTool() {
      // a drag in progress is cancelled first (the tool's `escape`), the tool ends on a second
      void viewer.run('tool.escape');
    },
    key(e) {
      if (e.key.toLowerCase() !== 'm' || e.metaKey || e.ctrlKey || e.altKey || inTextField(e)) return false;
      if (!plugin.commands.get('tool.set') || !plugin.commands.get('measurement.start')) return false;
      void viewer.run('tool.set', { tool: 'measure' });
      return true;
    },
    attach(canvas) {
      detach();
      canvasEl = canvas;
      /**
       * The menu at a client point: the atom menu on something, else the canvas menu, through their routes. The kind is
       * known only after `scene.pick` answers, so the canvas opens it itself (`openRouteMenu`) rather than through
       * `installMenuRoutes`, whose `find` is synchronous; its gesture is the canvas's own (`rightClick`, `longPress`).
       * Its first row takes the focus on every path, as the canvas's menus always did (no `pointer` opening).
       */
      const open = (at: { x: number; y: number }) => {
        const rect = canvas.getBoundingClientRect();
        const point = [at.x - rect.left, at.y - rect.top] as const;
        const ringed = { keyboard: true };
        void (async () => {
          const hit = await pick(point);
          if (!hit) return void openRouteMenu(viewer.root, menus, CanvasTarget, at, ringed);
          const atom = await pick(point, 'element');
          const target: StageMenuTarget = {
            kind: 'atom',
            target: hit.target,
            label: hit.label,
            ...(atom ? { atom: atom.target } : {}),
          };
          openRouteMenu(viewer.root, menus, target, at, ringed);
        })();
      };
      // a right click within the click slop, never a right drag (a pan); the browser's menu suppressed on the canvas
      const offRight = rightClick(canvas, plugin.config.interaction.clickSlopPx.pointer, open);
      // a press held on touch is the right-click (iOS sends no contextmenu): `@molstar/ui`'s one gesture
      const offPress = longPress(canvas, { onPress: (at) => open(at) });
      detach = () => {
        offRight();
        offPress();
        detach = () => {};
      };
    },
    dispose() {
      detach();
      for (const s of subs) s.unsubscribe();
      stage.showInRow('selection', false);
      model.dispose();
    },
  };
}
