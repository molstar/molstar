/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The hosts' one contract (viewer › Hosts): v5's viewer options (`Viewer.create(element, options)`) as
// `StructHostOptions`, mapped onto the plugin spec (`hostPluginSpec`), the viewer spec (`hostViewerSpec`), the canvas
// (`hostCanvasHost`) and the layout commands after creation (`applyHostOptions`); v5's loading calls as
// `StructHostLoad`s run in order (`runHostLoads`). `createStructViewerHost` makes the plugin and the viewer in an element
// from them; the custom element (`element.ts`) and the app's URL (`apps/struct-viewer`) read their options into the same
// shapes. Its own entry (`@molstar/struct-viewer/host`): it composes the default plugin, which the root never imports.

import { batch, derive, type ReadonlyState } from '@molstar/core/reactive';
import { railGroup, type ShellLayout } from '@molstar/ui/shell/layout';
import { isDebugMode, isTimingMode, setDebugMode, setTimingMode } from '@molstar/core/util/debug';
import { getStatsDisplayOn } from '@molstar/graphics/canvas3d/helper/stats-display';
import {
  codedError,
  createStructPlugin,
  type StructPlugin,
  type StructPluginOptions,
  type StructPluginSpec,
  type StructResult,
} from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import type { ControlsDisplay, PanelState } from './commands.js';
import { type CanvasHostMaker, type DomCanvasOptions, domCanvasHost } from './dom-canvas-host.js';
import { runHostLoads, type StructHostLoad } from './host-loads.js';
import type { ViewerBackground } from './page-background.js';
import { domPorts } from './ports.js';
import { setPageTheme } from './theme.js';
import { InitShape, LoadsShape, OriginShape, type ShowOptions, ShowShape } from './host-shapes.js';
import { checkShape } from './shape.js';
import { markElement } from '@molstar/seq-viewer/sequence-call';
import { sectionWhy } from './panels/panel.js';
import { panelOf } from './panels/viewer-panels.js';
import { type PanelChange, PanelChangeShape } from './values.js';
import type { ThemeName } from '@molstar/ui/styles/theme';
import { DefaultStructViewerSpec, type StructViewerSpec } from './spec.js';
import { createStructViewer, type StructViewer } from './viewer.js';

export {
  DefaultStateServer,
  hostLoadCommand,
  runHostLoads,
  type StructHostLoad,
  type StructHostLoadOptions,
} from './host-loads.js';
export type { ViewerBackground } from './page-background.js';

/** v5's density servers by `map-provider` (`volumeStreamingServer`). */
export const MapProviders: Readonly<Record<string, string>> = {
  pdbe: 'https://www.ebi.ac.uk/pdbe/densities',
  rcsb: 'https://maps.rcsb.org',
};

/**
 * v5's `ViewerOptions` a host gives, by what they do here (viewer › Hosts, the table of v5's names). Every item is
 * optional; one left out keeps the composition's own.
 */
export interface StructHostOptions {
  /** The embedded layout (the rail hidden, nothing kept): the host's choice, never the width's. */
  readonly embedded?: boolean;
  /** v5's `layoutShowControls: false` (`hidden`), `collapseLeftPanel` (`collapsed`): `view.set-layout { panel }`. */
  readonly panel?: PanelState;
  /**
   * The tab open at start, by its part's id or that id's last word (`scene`, `selection`): `layout.start`. Default: Home,
   * or Scene where the page loads something itself.
   */
  readonly view?: string;
  /** The panel's width, px (the person may still drag it): `view.set-layout { width }`. */
  readonly panelWidth?: number;
  /** v5's `layoutControlsDisplay` (`reactive`: `auto`, `portrait`: `compact`, `landscape`: `desktop`). */
  readonly controls?: ControlsDisplay;
  /** v5's `layoutIsExpanded`: the canvas takes the viewer (`view.expand`). */
  readonly expanded?: boolean;
  readonly theme?: ThemeName;
  /** The empty stage's mark (default on). */
  readonly splash?: boolean;
  /** v5's `pdbProvider`: `pdbe` (default), `rcsb`, `pdbj` (`config.data.providers.pdb`). */
  readonly pdbProvider?: 'pdbe' | 'rcsb' | 'pdbj';
  /** v5's `emdbProvider`: the EMDB maps' density server, `pdbe` (default) or `rcsb` (an `emdb` load's `provider`). */
  readonly emdbProvider?: 'pdbe' | 'rcsb';
  /** v5's `volumeStreamingServer` (`map-provider`'s URL); `null`: streaming refused. */
  readonly volumeStreamingServer?: string | null;
  /** v5's `pluginStateServer`: where `snapshot-id` reads (default v5's). */
  readonly stateServer?: string;
  /** v5's `pixelScale`, `pickScale`, `pickPadding`, `transparency`, `resolutionMode`: the device settings for this run (over the kept ones, never kept). */
  readonly pixelScale?: number;
  readonly pickScale?: number;
  readonly pickPadding?: number;
  readonly transparency?: 'blended' | 'wboit' | 'dpoit';
  readonly resolutionMode?: 'auto' | 'scaled' | 'native';
  /** The v6 viewers' `graphicsBackend` (5.x's `preferWebgl1`: `webgl1`), v5's `powerPreference`: the device's. */
  readonly graphicsBackend?: 'auto' | 'webgpu' | 'webgl' | 'webgl2' | 'webgl1';
  readonly powerPreference?: 'default' | 'high-performance' | 'low-power';
  /** v5's `allowMajorPerformanceCaveat`, its default off: a context the browser marks slow (software) is refused. */
  readonly allowMajorPerformanceCaveat?: boolean;
  /** For development: the canvas's display of frame times and memory on, a device setting for this run (`stats`). */
  readonly stats?: boolean;
  /** v5's `illumination`: the look's illumination on in a new view (`config.canvas.lookDefaults`). */
  readonly illumination?: boolean;
  /**
   * What is behind the picture (v5's `viewportBackgroundColor`), saved in nothing: a color, one of the page's own
   * followed (`var(--…)`), or one for the light themes and one for the dark ones.
   */
  readonly background?: ViewerBackground;
  /**
   * v5's `debug-mode` (the core's debug mode, the log's debug lines) and `timing-mode` (the core's timings). The core's
   * modes are the process's, every viewer's on the page: held while a host that set them lives, put back after the last.
   */
  readonly debug?: boolean;
  readonly timing?: boolean;
}

/** `spec` with the options' configuration over it (providers, the look a view starts with, the device, debug). */
export function hostPluginSpec(spec: StructPluginSpec, o: StructHostOptions): StructPluginSpec {
  const config = { ...(spec.config ?? {}) } as Record<string, any>;
  if (o.pdbProvider) config.data = { ...config.data, providers: { ...config.data?.providers, pdb: o.pdbProvider } };
  if (o.volumeStreamingServer !== undefined)
    config.volume = {
      ...config.volume,
      streaming: { ...config.volume?.streaming, server: o.volumeStreamingServer },
    };
  const look: Record<string, any> = {};
  if (o.illumination !== undefined) look.illumination = { on: o.illumination };
  if (Object.keys(look).length) {
    const before = config.canvas?.lookDefaults;
    config.canvas = {
      ...config.canvas,
      lookDefaults: { ...(before && before !== 'engine' ? before : {}), ...look },
    };
  }
  const device: Record<string, unknown> = {};
  if (o.pixelScale !== undefined) device.pixelScale = o.pixelScale;
  if (o.pickScale !== undefined) device.pickScale = o.pickScale;
  if (o.pickPadding !== undefined) device.pickPadding = o.pickPadding;
  if (o.transparency !== undefined) device.transparency = o.transparency;
  if (o.resolutionMode !== undefined) device.resolutionMode = o.resolutionMode;
  // the device's choice has no plain `webgl` (WebGL2, then WebGL1): the canvas host takes it as given
  if (o.graphicsBackend !== undefined && o.graphicsBackend !== 'webgl') device.backend = o.graphicsBackend;
  if (o.powerPreference !== undefined) device.powerPreference = o.powerPreference;
  if (o.stats !== undefined) device.stats = o.stats ? getStatsDisplayOn() : { name: 'off', params: {} };
  if (Object.keys(device).length) {
    const overrides = config.settings?.overrides ?? {};
    config.settings = {
      ...config.settings,
      overrides: { ...overrides, device: { ...overrides.device, ...device } },
    };
  }
  // this visit's: over the theme a store kept, never kept itself
  if (o.theme !== undefined) {
    const overrides = config.settings?.overrides ?? {};
    config.settings = {
      ...config.settings,
      overrides: { ...overrides, layout: { ...overrides.layout, theme: o.theme } },
    };
  }
  if (o.debug) config.reporting = { ...config.reporting, log: { ...config.reporting?.log, debug: true } };
  return { ...spec, config };
}

/**
 * `spec` with the options' layout and splash over it. Not their theme: it is the plugin's settings' (`hostPluginSpec`),
 * over the spec's, which shows again once the page takes its own back.
 */
export function hostViewerSpec(spec: StructViewerSpec, o: StructHostOptions): StructViewerSpec {
  return {
    ...spec,
    ...(o.embedded || o.view
      ? {
          layout: {
            ...spec.layout,
            ...(o.embedded ? { mode: 'embedded' as const } : {}),
            ...(o.view ? { start: o.view } : {}),
          },
        }
      : {}),
    ...(o.splash !== undefined ? { splash: o.splash } : {}),
    ...(o.background !== undefined ? { background: o.background } : {}),
  };
}

/** The page's canvas host with the options' backend and caveat (the device settings' at attach otherwise). */
export function hostCanvasHost(o: StructHostOptions): CanvasHostMaker {
  const made = (device: DomCanvasOptions): DomCanvasOptions => ({
    ...device,
    // v5's `webgl` (WebGL2, then WebGL1) is not a device choice: the option's own
    ...(o.graphicsBackend === 'webgl' ? { backend: 'webgl' } : {}),
    // v5's default: off, a slow (software) context refused
    failIfMajorPerformanceCaveat: !(o.allowMajorPerformanceCaveat ?? false),
  });
  const host: CanvasHostMaker = (element, device) => domCanvasHost(element, made(device));
  host.request = (backends, device) => domCanvasHost.request(backends, made(device));
  return host;
}

/**
 * The core's debug and timing modes are the process's, never a viewer's (`@molstar/core/util/debug`): a host that
 * turns one on holds it, and the last holder's release puts back what was there before the first.
 */
const ModeHolds = { debug: 0, timing: 0, debugBefore: false, timingBefore: false };

/** Holds the modes the options turn on; the release (once) lets them go. */
export function holdDebugModes(o: Pick<StructHostOptions, 'debug' | 'timing'>): () => void {
  const debug = !!o.debug;
  const timing = !!o.timing;
  if (debug && ModeHolds.debug++ === 0) {
    ModeHolds.debugBefore = isDebugMode;
    setDebugMode(true);
  }
  if (timing && ModeHolds.timing++ === 0) {
    ModeHolds.timingBefore = isTimingMode;
    setTimingMode(true);
  }
  let released = false;
  return () => {
    if (released) return;
    released = true;
    if (debug && --ModeHolds.debug === 0) setDebugMode(ModeHolds.debugBefore);
    if (timing && --ModeHolds.timing === 0) setTimingMode(ModeHolds.timingBefore);
  };
}

/**
 * What the options do once the viewer is made: the panel, the controls, expanded; the debug and timing modes held
 * (`holdDebugModes`). Returns the release of those modes, for the viewer's disposal.
 */
export async function applyHostOptions(viewer: StructViewer, o: StructHostOptions): Promise<() => void> {
  const release = holdDebugModes(o);
  const run = viewer.plugin.commands as unknown as UntypedRun;
  // embedded is the host's: its controls stay as embedded puts them
  const controls = o.controls !== undefined && !o.embedded ? o.controls : undefined;
  if (o.panel !== undefined || controls !== undefined || o.panelWidth !== undefined)
    told(
      await run.run(
        'view.set-layout',
        {
          ...(o.panel !== undefined ? { panel: o.panel } : {}),
          ...(controls ? { controls } : {}),
          ...(o.panelWidth !== undefined ? { width: o.panelWidth } : {}),
        },
        Host,
      ),
    );
  if (o.expanded) await run.run('view.expand', { on: true }, Host);
  return release;
}

/** What `createStructViewerHost` takes beside the element. */
export interface StructViewerHostInit {
  /** Default `DefaultStructPluginSpec()`. */
  readonly pluginSpec?: StructPluginSpec;
  /** Default `DefaultStructViewerSpec()`. */
  readonly viewerSpec?: StructViewerSpec;
  /** Default the page's (`domPorts()`), keeping nothing (no `persistKey`: several viewers on a page). */
  readonly ports?: StructPluginOptions;
  readonly options?: StructHostOptions;
  /** Loaded after the viewer is up, in order, as the host's. */
  readonly loads?: readonly StructHostLoad[];
  /** The page loads something itself once the viewer is there (`load`): it opens as with `loads`, on Scene. */
  readonly loadsLater?: boolean;
  /** Default the page's (`domCanvasHost` with the options'); `null` none (a test in jsdom). */
  readonly canvasHost?: CanvasHostMaker | null;
}

/** A viewer in a host's element (v5's `Viewer`): the plugin, the viewer, its loads, its disposal. */
export interface StructViewerHost {
  readonly plugin: StructPlugin;
  readonly viewer: StructViewer;
  readonly options: StructHostOptions;
  /** The init's loads, run after creation (resolved when they ran). */
  readonly loaded: Promise<readonly StructResult[]>;
  /** v5's loading calls: loads in order, as the host's. Rejects on what is no load, and once the viewer is disposed. */
  load(...loads: StructHostLoad[]): Promise<readonly StructResult[]>;
  /**
   * Loads in order as `origin`: `url` for what a page's markup or a link names (the custom element's attributes, the
   * URL), read under that origin's policy (an embedding's hosts list, no private network); `host` for the host's code.
   */
  loadAs(origin: 'url' | 'host', ...loads: StructHostLoad[]): Promise<readonly StructResult[]>;
  /**
   * Shows a tab or a panel, as the page's doing: "now show this". `view` is a part's id or its last word (`selection`),
   * `section` one of its sections (`color`); a panel that was hidden or folded opens. Rejects with what is there when it
   * names none.
   */
  show(view: string, options?: ShowOptions): Promise<void>;
  /** The tab on screen beside the canvas, by its part's id; none while the panel is folded or hidden. */
  readonly shown: ReadonlyState<string | undefined>;
  /**
   * The panel from now on: `panel` `full`, `collapsed` to its tabs or `hidden`, `width` px; one left out stays as it is.
   * Rejects with what is allowed on a value that is none.
   */
  setPanel(change: PanelChange): Promise<void>;
  /**
   * The UI's theme from now on (a page that turned dark), as `options.theme` at creation: the page's, kept nowhere; what
   * the person picks later in the viewer's own menu is over it. A `background` of the page's own is read again too.
   */
  setTheme(theme: ThemeName): Promise<void>;
  /** The viewer, then the plugin: nothing of either is left on the page. Twice is once. */
  dispose(): Promise<void>;
}

/**
 * The viewer in `target` (an element, or its id: v5's `Viewer.create(elementOrId, options)`), sized by it: the plugin
 * made, the viewer over it, the options applied, the loads run (viewer › Hosts › Embedding). Several on a page each own
 * their plugin; a creation that fails disposes what it made before it rejects.
 */
export async function createStructViewerHost(
  target: HTMLElement | string,
  init: StructViewerHostInit = {},
): Promise<StructViewerHost> {
  const element = typeof target === 'string' ? document.getElementById(target) : target;
  if (!element) throw new Error(`No element with the id "${target}"`);
  checkShape('createStructViewerHost', InitShape, init);
  const o = init.options ?? {};
  // loaded only where none is given: a host with its own composition never carries the default's code
  const spec = init.pluginSpec ?? (await import('@molstar/struct-plugin/default')).DefaultStructPluginSpec();
  const plugin = await createStructPlugin(hostPluginSpec(spec, o), init.ports ?? domPorts());
  let viewer: StructViewer;
  try {
    const canvasHost = init.canvasHost === undefined ? hostCanvasHost(o) : init.canvasHost;
    viewer = await createStructViewer(
      plugin,
      element,
      hostViewerSpec(init.viewerSpec ?? DefaultStructViewerSpec(), o),
      {
        ...(canvasHost ? { canvasHost } : {}),
        loadsLater: !!init.loads?.length || !!init.loadsLater,
        load: (...loads) => load(...loads),
      },
    );
  } catch (e) {
    await plugin.dispose();
    throw e;
  }
  let releaseModes: () => void;
  try {
    releaseModes = await applyHostOptions(viewer, o);
  } catch (e) {
    await viewer.dispose();
    await plugin.dispose();
    throw e;
  }
  let disposed: Promise<void> | undefined;
  const alive = () => {
    if (disposed) throw codedError('struct.viewer.disposed', 'The viewer was disposed: make another');
  };
  // Home as the viewer opened it, nobody having moved since: the page's first load leaves it for what it brings
  const { shell } = viewer;
  const shown = derive(shell.layout, panelView);
  const asked = o.view ?? init.viewerSpec?.layout?.start;
  const start = shell.layout.value;
  let atHome = asked === undefined && !init.loads?.length && !init.loadsLater;
  const loadAs = async (origin: 'url' | 'host', ...loads: StructHostLoad[]) => {
    alive();
    checkShape('loadAs', OriginShape, origin);
    checkShape('load', LoadsShape, loads);
    if (atHome && loads.length) {
      atHome = false;
      const { value } = shell.layout;
      const [now, first] = [panelView({ ...value, rail: true }), panelView({ ...start, rail: true })];
      const scene = plugin.commands.offers('view.open', { view: 'core.tab.scene' });
      if (now === 'core.tab.home' && first === now && scene && value.rail === start.rail)
        batch(() => {
          shell.show('core.tab.scene');
          if (!value.rail) shell.toggleRail(false);
        });
    }
    return runHostLoads(plugin, loads, { ...o, origin });
  };
  const layoutRun = plugin.commands as unknown as UntypedRun;
  const load = (...loads: StructHostLoad[]) => loadAs('host', ...loads);
  const made: StructViewerHost = {
    plugin,
    viewer,
    options: o,
    loaded: load(...(init.loads ?? [])),
    load,
    loadAs,
    async show(view, options = {}) {
      alive();
      checkShape('show', ShowShape, options);
      const { section, context } = options;
      const args = { view, ...(section ? { section } : {}), ...(context ? { context } : {}) };
      told(await layoutRun.run('view.open', args, Host));
      const why = section ? sectionWhy(panelOf(shown.value), section, viewer.places) : undefined;
      if (why) plugin.models.log.write({ text: why, kind: 'warning', code: 'struct.viewer.unknown-section' });
    },
    shown,
    async setPanel(change) {
      alive();
      checkShape('setPanel', PanelChangeShape, change);
      const { panel, width } = change;
      if (panel === undefined && width === undefined)
        throw invalid('setPanel was given no panel and no width', 'panel');
      const args = { ...(panel === undefined ? {} : { panel }), ...(width === undefined ? {} : { width }) };
      told(await layoutRun.run('view.set-layout', args, Host));
    },
    async setTheme(theme) {
      alive();
      setPageTheme(plugin, theme);
    },
    dispose() {
      disposed ??= (async () => {
        unmark();
        await viewer.dispose();
        await plugin.dispose();
        releaseModes();
      })();
      return disposed;
    },
  };
  const unmark = markElement(
    element,
    () => made,
    (o) => plugin.describe(o),
  );
  return made;
}

const invalid = (message: string, field: string) =>
  codedError('struct.viewer.invalid-value', message, undefined, undefined, { field });

/** A run the page made by a method: refused, it throws, with the specific code. */
function told(r: StructResult): void {
  if (!r.ok) throw codedError(r.detail?.code ?? r.code, r.message, r.hint, undefined, r.detail?.data);
}

/** The tab the panel shows: none while it is folded or hidden. */
function panelView(l: ShellLayout): string | undefined {
  const g = l.rail ? railGroup(l) : undefined;
  return g && !g.fold ? g.active : undefined;
}

const Host = { origin: 'host' } as const;

interface UntypedRun {
  run(id: string, args: object, options: { origin: 'url' | 'host' }): Promise<StructResult>;
}
