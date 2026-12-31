/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Panels of the viewer in a page's own elements, with no viewer (viewer › Hosts › Panels alone). Its own entry
// (`@molstar/struct-viewer/ui`), which imports no part of the shell, the stage or the viewer's list of parts.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import {
  codedError,
  type StructCode,
  type StructOrigin,
  type StructPlugin,
  type StructResult,
  type StructValue,
} from '@molstar/struct-plugin';
import { ScrollArea } from '@molstar/ui/components/scroll-area/scroll-area';
import type { SectionSource } from '@molstar/ui/shell/section-list';
import type { ShellSection } from '@molstar/ui/shell/shell-model';
import { ViewHost } from '@molstar/ui/shell/view-host';
import type { StatusKind } from '@molstar/ui/status/status-model';
import { LoadOnce } from '@molstar/ui/load-once';
import type { ThemeName } from '@molstar/ui/styles/theme';
import { type HostsRequest, hostsPromptOf, onScreen } from './hosts-request.js';
import { answerLine } from './panels/answer-line.js';
import { ControlView } from './panels/control.js';
import { ExportPanel } from './panels/export.js';
import { panelHost, refuseTaken } from './panels/host.js';
import { mountRoot, PanelFill } from './panels/mount-root.js';
import type { MenuSpot } from './panels/page-menu.js';
import { checkNeeds, type PanelContext, type PanelRecord, sectionWhy } from './panels/panel.js';
import { SceneInspectorPart, ScenePanel } from './panels/scene.js';
import { SelectionPanel } from './panels/selection.js';
import { SelectionBarPart, SelectionFieldPart, SelectionModePart } from './panels/selection-pick.js';
import { StatusPart } from './panels/status.js';
import { undoEndsAtPage } from './page-history.js';
import { fail, plainOverrides, plainPart } from './part-check.js';
import { composePlaces } from './places.js';
import { boolean, checkShape, fields, fn, meant, string, taken } from './shape.js';
import { SpecShape } from './spec-shapes.js';
import type {
  LazyStructViewerExtension,
  PlaceContribution,
  StructPartOverrides,
  StructParts,
  StructViewerExtension,
  StructViewerSpec,
} from './spec.js';
import { isGroup, type Made, statusBridge, tellsItsEnd } from './status.js';
import { menuCode, type OpenAt } from './lead-commands.js';
import { addPanelsCommands } from './ui-commands.js';
import { setUiOf, structUiOf } from './ui-of.js';
import { themeProblem } from './values.js';
import type { MenuRequest } from './views/menu/menu-model.js';
import { mountCanvasMenus } from './views/selection/mount-canvas-menus.js';
import { mountSequenceBand, type SequenceBandOptions } from './views/sequence/sequence-band.js';

export { mountCanvasMenus, mountSequenceBand, structUiOf };
export type { SequenceBandOptions };

/**
 * What a page mounts alone, and the one list of it: what `mount`, `add`, `overrides` and the spec's fields take follows
 * (viewer › Hosts › Panels alone, What mounts).
 */
const Mountable = [
  ScenePanel,
  SceneInspectorPart,
  ExportPanel,
  SelectionPanel,
  SelectionModePart,
  SelectionFieldPart,
  SelectionBarPart,
  StatusPart,
] as const satisfies readonly PanelRecord[];
type Mounted = (typeof Mountable)[number];
const Panels: readonly PanelRecord[] = Mountable;
const PartIds = Panels.map((p) => p.id);

/** The places of the parts these panels draw. */
type UiPlace = Mounted['places'][number];
/** A part for one of them. */
type UiPart<P = UiPlace, C = PlaceContribution> = P extends UiPlace
  ? C extends { readonly place: infer Q }
    ? P extends Q
      ? C & { readonly place: P }
      : never
    : never
  : never;
/** What an override may name: an extension's sections of a panel, a panel's own pieces. */
type PanelPartId = {
  [K in keyof StructParts]: StructParts[K] extends { readonly place: UiPlace }
    ? K
    : K extends `${Mounted['pieces'][number]}${string}`
      ? K
      : never;
}[keyof StructParts];

/** The part of a viewer's spec that is a panel's; a field of the stage or the layout is refused. */
export interface StructUiSpec extends Pick<StructViewerSpec, Mounted['spec'][number]> {
  /** Parts of the page's own: sections beside the panel's, a row or its parts and actions in Scene, an editor. */
  readonly add?: readonly UiPart[];
  /** By part id: `null` removes it, an object patches its fields. */
  readonly overrides?: Pick<StructPartOverrides, PanelPartId>;
  /** Extensions' viewer parts (each needs its plugin part composed): their parts of a panel, the rest left. */
  readonly extensions?: readonly (StructViewerExtension | LazyStructViewerExtension)[];
  /** Default the page's: light or dark, and the surfaces, by the color painted behind each panel, followed. */
  readonly theme?: ThemeName;
  /** Undo, redo and Escape inside a panel (default on); `false` for a page with an undo of its own. */
  readonly keys?: boolean;
  /**
   * Opens what a panel's control leads to and the page has mounted no panel for: `view` by its part's id
   * (`core.tab.scene`). Without it those controls are not drawn.
   */
  readonly open?: (view: string, at: OpenAt) => void;
}

/** What a run ended with, or a panel said, and who asked. */
export interface StructUiAnswer {
  readonly text: string;
  readonly kind: StatusKind;
  readonly origin: StructOrigin;
  /** The command that ran (`group`: several of a press, as one); none: what a panel did itself. */
  readonly command?: string;
  /** Why it failed; the run's whole result is its caller's. */
  readonly code?: string;
}

/** What a file asks before it opens: hosts that are not on the list (`unknownHosts: 'ask'`). */
export interface StructUiQuestion extends Omit<HostsRequest, 'id'> {
  allow(): void;
  /** Nothing of the file opens. */
  cancel(): void;
}

/** What `mount` mounts. */
export type StructUiPartId = Mounted['id'];

export interface StructPanel {
  /**
   * Opens a section of it (`camera`) and brings it into view; `context` as `view.open`'s (`{ output }`). Answers as a run
   * does: a section it has not, by name (`not-found`), a panel disposed (`blocked`).
   */
  show(what: OpenAt): StructResult<void>;
  dispose(): void;
}

export interface StructControlOptions {
  /** Its name beside it; default the value's own ("Isovalue"). */
  readonly label?: string;
  /** The control alone, its name for a reader only: the page has its own beside it. */
  readonly compact?: boolean;
}

export interface StructControl {
  /** Takes it out of the page; the value is the page's. */
  dispose(): void;
}

export interface StructUi {
  readonly plugin: StructPlugin;
  /** A part in `target` (an element, or its id): once each. Its code loads now, and it says so. */
  mount(id: StructUiPartId, target: HTMLElement | string): StructPanel;
  /**
   * One control in `target` (an element, or its id) for one value of the scene: a slider, a color, a switch or a choice,
   * by what the value is. `ui.control(plugin.value('density', 'isovalue'), 'level')`. A value may have several, and an
   * element of the page's own beside them.
   */
  control(value: StructValue<any, any>, target: HTMLElement | string, options?: StructControlOptions): StructControl;
  /** The last answer: a press's end, and what the plugin did itself and failed. A run of the page's answers the page. */
  readonly status: ReadonlyState<StructUiAnswer | undefined>;
  /**
   * The question a file waits on: the panels ask it where the line is. A page that follows this state asks it itself, and
   * the panels do not.
   */
  readonly question: ReadonlyState<StructUiQuestion | undefined>;
  /** The page's theme for this ui's panels; none: the spec's, else what is behind each, read again. */
  setTheme(theme: ThemeName | undefined): void;
  /** Takes every part out of the page; the plugin stays the page's. Also as the plugin is disposed. */
  dispose(): void;
}

const { fields: ViewerFields } = SpecShape as unknown as { readonly fields: Readonly<Record<string, any>> };
/** The viewer's fields a page's panels read, and the page's own. */
const SpecFields = {
  ...Object.fromEntries(
    ['add', 'overrides', 'extensions', 'theme', ...Panels.flatMap((p) => p.spec)].map((k) => [k, ViewerFields[k]]),
  ),
  keys: boolean,
  open: fn,
};
const UiSpecShape = fields<StructUiSpec>(SpecFields as never, {});

/** The sections by their slot, and which are open: the shell's part in it. */
function sectionSource(all: readonly ShellSection[]): SectionSource {
  const slots = new Map<string, ReadonlyState<readonly ShellSection[]>>();
  const open = new Map<string, boolean>();
  return {
    sections(slot) {
      let s = slots.get(slot);
      if (!s) {
        const of = all.filter((x) => x.slot === slot).sort((a, b) => (a.order ?? 0) - (b.order ?? 0));
        slots.set(slot, (s = new State<readonly ShellSection[]>(of).asReadonly));
      }
      return s;
    },
    sectionOpen: (view, section) => open.get(`${view}/${section}`),
    setSectionOpen: (view, section, on) => void open.set(`${view}/${section}`, on),
  };
}

/** What a panel says (viewer › Hosts › Panels alone, Answers): a press's end, and what the plugin did itself and failed. */
const says = (e: Made, failed: boolean) =>
  e.within === undefined && (e.by === 'press' || (failed && e.by === 'behavior'));

/** The last answer (`StructUi.status`): what the line posts, and the ends its line passes over. */
function answers(plugin: StructPlugin) {
  const last = new State<StructUiAnswer | undefined>(undefined);
  type Asked = Omit<StructUiAnswer, 'text' | 'kind'>;
  // what the line is told of now: heard before it and after it
  let asked: Asked | undefined;
  let gesture: Asked | undefined;
  let said = false;
  const { command, history } = plugin.events;
  const before = [
    command.subscribe((e) => {
      asked = {
        origin: e.origin,
        command: e.id,
        ...(e.result.ok ? {} : { code: e.result.detail?.code ?? e.result.code }),
      };
      if (e.gestureOpen) gesture = asked;
      said = false;
    }),
    // a gesture's step is told as it ends: its last run's
    history.subscribe((e) => void (e.gesture !== undefined && (asked = gesture))),
    // a pressed group, and a press refused before it ran, are no run's end
    plugin.commands.outcomes.subscribe((o) => {
      const code = 'code' in o ? o.code : undefined;
      if (isGroup(o) || code || o.kind === 'blocked')
        asked = {
          origin: 'person',
          command: o.command.id,
          ...(o.kind === 'done' ? {} : { code: code ?? (o.kind === 'cancelled' ? 'aborted' : o.kind) }),
        };
    }),
  ];
  const { status, dispose } = statusBridge(plugin, { says });
  const shown = status.current.listen((m) => {
    if (!m) return;
    said = true;
    last.set({ text: m.text, kind: m.kind, ...(asked ?? { origin: 'person' }) });
  });
  const after = [
    command.subscribe((e) => {
      const { message, ok } = e.result;
      const told = says(e, !ok) && !e.quiet && !e.gestureOpen && (!ok || tellsItsEnd(plugin, e.id));
      if (!said && told && message && asked)
        last.set({
          text: message,
          kind: e.result.ok ? 'success' : e.result.code === 'blocked' ? 'warning' : 'error',
          ...asked,
        });
      asked = undefined;
    }),
    history.subscribe(() => void (asked = undefined)),
    plugin.commands.outcomes.subscribe(() => void (asked = undefined)),
  ];
  return {
    last,
    status,
    dispose() {
      for (const s of [...before, ...after]) s.unsubscribe();
      shown();
      dispose();
    },
  };
}

const ControlShape = fields<StructControlOptions>({ label: string, compact: boolean }, {});

function elementOf(target: HTMLElement | string): HTMLElement {
  const element = typeof target === 'string' ? document.getElementById(target) : target;
  if (!element) throw new Error(`No element with the id "${target}"`);
  return element;
}

const gone = () => codedError('struct.viewer.disposed', 'The ui is disposed: make another.');

/**
 * Panels of the viewer over `plugin` (viewer › Hosts › Panels alone): `mount` puts one in an element of the page. One
 * `ui` a plugin; `structUiOf(plugin)` gives it to who knows only the plugin.
 */
export function createStructUi(plugin: StructPlugin, given: StructUiSpec = {}): StructUi {
  checkShape('createStructUi', UiSpecShape, given);
  const spec = taken(given, Object.keys(SpecFields)) as StructUiSpec;
  const composed = composePlaces(
    plugin,
    {
      places: Panels.flatMap((p) => (p.halfOf ? [] : (p.parts ?? []))),
      add: spec.add?.map(plainPart),
      overrides: plainOverrides(spec.overrides ?? {}),
      extensions: spec.extensions,
    },
    Panels,
  );
  const { places } = composed;
  refuseTaken(plugin);
  let over = false;
  plugin.events.command.subscribe({ complete: () => void (over = true) }).unsubscribe();
  if (over) throw codedError('struct.plugin.disposed', 'The plugin is disposed: make another.');
  undoEndsAtPage(plugin);

  const theme = new State<ThemeName | undefined>(spec.theme);
  const told = answers(plugin);
  const { status } = told;
  const base = panelHost(plugin, { composed, spec, status });
  const mounted = new Map<string, StructPanel>();
  /** What was pressed last, and in which panel: the command menu opens under it. */
  let spot: MenuSpot | undefined;
  const menu = new LoadOnce(() => import('./panels/page-menu.js').then((m) => new m.PageMenu(plugin)));
  const changed = new State(0);
  const host = { ...base.host, apart: (id: string) => derive(changed, () => mounted.has(id)) };
  const source = sectionSource(base.sections((ctx) => ctx));
  const prompt = hostsPromptOf(plugin);
  const question = derive(prompt?.pending ?? new State<HostsRequest | undefined>(undefined), (r) => {
    if (!r) return undefined;
    const { id, ...asked } = r;
    return { ...asked, allow: () => void prompt!.answer(id, 'allow'), cancel: () => void prompt!.answer(id, 'cancel') };
  });

  const line = answerLine(plugin, status, prompt);
  /** What each mounted part reads behind it. */
  const behind = new Set<() => void>();

  let disposed = false;
  const mount = (id: StructUiPartId, target: HTMLElement | string): StructPanel => {
    if (disposed) throw gone();
    const record = Panels.find((p) => p.id === id);
    if (!record)
      return fail('struct.viewer.unknown-part', `'${id}' is no part a page mounts alone${meant(id, PartIds)}`, id);
    if (mounted.has(id)) fail('struct.viewer.part-mounted', `'${id}' is mounted already: dispose it first`, id);
    checkNeeds(record, plugin);
    const element = elementOf(target);
    const subject = new State<unknown>(undefined);
    // each `show` at a section is a new one
    const focus = new State<string | undefined>(undefined, () => false);
    const panel: StructPanel = {
      show({ section, context }) {
        const no = (code: 'blocked' | 'not-found', message: string, detail: StructCode): StructResult<void> => ({
          ok: false,
          code,
          message,
          ...(section !== undefined ? { field: 'section' } : {}),
          detail: { code: detail },
        });
        if (mounted.get(id) !== panel)
          return no('blocked', `The panel '${id}' is disposed: mount it again`, 'struct.viewer.disposed');
        const why = section === undefined ? undefined : sectionWhy(record, section, places);
        if (why) return no('not-found', why, 'struct.viewer.unknown-section');
        if (context !== undefined) subject.set(context);
        if (section !== undefined) focus.set(section);
        return { ok: true, result: {} };
      },
      dispose() {
        if (mounted.get(id) !== panel) return;
        mounted.delete(id);
        behind.delete(root.read);
        menu.value?.left(root.element);
        if (spot?.root === root.element) spot = undefined;
        root.dispose();
        leave();
        changed.set(changed.value + 1);
      },
    };
    mounted.set(id, panel);
    const leave = line.add(id, !record.view);
    changed.set(changed.value + 1);
    const root = mountRoot(element, {
      id,
      theme,
      ...(record.region ? { region: record.label } : {}),
      ...(record.fill ? { fill: true } : {}),
      ...(record.view
        ? {
            pressed: (on: Element) => {
              line.pressed(id);
              // the line's Retry opens the menu where it was asked for
              if (on.closest('[data-panel-foot]')) return;
              spot = { root: root.element, anchor: on.closest('button, [role="treeitem"]') ?? on };
            },
          }
        : {}),
      ...(record.view && spec.keys !== false ? { keys: plugin } : {}),
    });
    behind.add(root.read);
    const { view } = record;
    if (!view) {
      root.render(() => line.view(id));
      return panel;
    }
    const ctx: PanelContext = {
      ref: id,
      subject,
      focus,
      placement: 'docked',
      close: () => panel.dispose(),
      plugin,
      viewer: { ...host, theme: root.theme },
      // a panel lays out by its own width, for a finger as the viewer's narrow layout does
      compact: root.touch,
      shell: source,
      around: {
        inFront: () => onScreen(root.element),
        commands: new State(undefined).asReadonly,
        mostHeight: new State(undefined).asReadonly,
        changedLabel: (label) => label,
      },
    };
    const drawn = () => <ViewHost renderer={view} ctx={ctx} {...(record.fill ? { class: PanelFill } : {})} />;
    root.render(() => (
      <>
        {record.fill ? drawn() : <ScrollArea>{drawn()}</ScrollArea>}
        <div data-panel-foot="">{line.view(id)}</div>
      </>
    ));
    return panel;
  };

  const controls = new Set<StructControl>();
  const control: StructUi['control'] = (value, target, options = {}) => {
    if (disposed) throw gone();
    checkShape('ui.control', ControlShape, options);
    if (typeof value?.onChange !== 'function')
      fail(
        'struct.viewer.invalid-value',
        "ui.control takes a value, then where it goes: ui.control(plugin.value('density', 'isovalue'), 'level')",
        'value',
      );
    const root = mountRoot(elementOf(target), {
      id: 'control',
      theme,
      ...(spec.keys !== false ? { keys: plugin } : {}),
    });
    behind.add(root.read);
    const ctx = { value, label: options.label, compact: !!options.compact };
    root.render(() => <ViewHost renderer={ControlView} ctx={ctx} />);
    const mountedControl: StructControl = {
      dispose() {
        if (!controls.delete(mountedControl)) return;
        behind.delete(root.read);
        root.dispose();
      },
    };
    controls.add(mountedControl);
    return mountedControl;
  };

  const ui: StructUi = {
    plugin,
    mount,
    control,
    status: told.last.asReadonly,
    question,
    setTheme(t) {
      if (disposed) throw gone();
      const why = t === undefined ? undefined : themeProblem(t);
      if (why) fail('struct.viewer.invalid-value', `theme: ${why}`, 'theme');
      theme.set(t ?? spec.theme);
      for (const read of behind) read();
    },
    dispose() {
      if (disposed) return;
      disposed = true;
      for (const panel of [...mounted.values(), ...controls]) panel.dispose();
      ended.unsubscribe();
      menu.value?.dispose();
      base.dispose();
      told.dispose();
      takeCommandsOff();
      setUiOf(plugin, undefined);
    },
  };
  // what a panel's control leads to
  const takeCommandsOff = addPanelsCommands(plugin, {
    isMounted: (view) => mounted.has(view),
    has: (view, section) =>
      section === undefined ||
      !sectionWhy(
        Panels.find((p) => p.id === view),
        section,
        places,
      ),
    changed: changed.asReadonly,
    show(view, at) {
      const panel = mounted.get(view);
      if (!panel) fail('struct.viewer.unknown-view', `There is no view '${view}' on this page`, view);
      const r = panel!.show(at);
      if (!r.ok) fail('struct.viewer.unknown-section', r.message, at.section ?? view);
    },
    ...(spec.open ? { open: spec.open } : {}),
    async menu(at) {
      const now = spot;
      const m = await menuCode(() => menu.load());
      if (disposed) return 'The page took its panels away';
      if (!now) return 'Press a control of a panel first: the menu opens under it';
      // its panel went meanwhile: nothing to open under
      return now.root.isConnected ? m.open(at as MenuRequest, now) : undefined;
    },
  });
  // the plugin's end completes its events
  const ended = plugin.events.command.subscribe({ complete: () => queueMicrotask(ui.dispose) });
  setUiOf(plugin, ui);
  return ui;
}
