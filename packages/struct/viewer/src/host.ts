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

import { isDebugMode, isTimingMode, setDebugMode, setTimingMode } from '@molstar/core/util/debug';
import { getStatsDisplayOn } from '@molstar/graphics/canvas3d/helper/stats-display';
import {
  type CanvasHost,
  createStructPlugin,
  type StructPlugin,
  type StructPluginOptions,
  type StructPluginSpec,
  type StructResult,
} from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import type { ControlsDisplay, PanelState } from './commands.js';
import { type DomCanvasOptions, domCanvasHost } from './dom-canvas-host.js';
import { domPorts } from './ports.js';
import type { ThemeName } from '@molstar/ui/styles/theme';
import { DefaultStructViewerSpec, type StructViewerSpec } from './spec.js';
import { createStructViewer, type StructViewer } from './viewer.js';

/** v5's default state server (`PluginConfig.State.DefaultServer`): where `snapshot-id` reads a saved state. */
export const DefaultStateServer = 'https://webchem.ncbr.muni.cz/molstar-state';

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
  /** v5's `layoutControlsDisplay` (`reactive`: `auto`, `portrait`: `compact`, `landscape`: `desktop`). */
  readonly controls?: ControlsDisplay;
  /** v5's `layoutIsExpanded`: the canvas takes the viewer (`view.expand`). */
  readonly expanded?: boolean;
  readonly theme?: ThemeName;
  /** The empty stage's mark (default on). */
  readonly splash?: boolean;
  /** v5's `pdbProvider`: `pdbe` (default), `rcsb`, `pdbj` (`config.data.providers.pdb`). */
  readonly pdbProvider?: string;
  /** v5's `emdbProvider`: the EMDB maps' density server, `pdbe` (default) or `rcsb` (an `emdb` load's `provider`). */
  readonly emdbProvider?: string;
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
  /** v5's `viewportBackgroundColor` (a number or `#rrggbb`): the look's background in a new view; not the theme's. */
  readonly backgroundColor?: number | string;
  /**
   * v5's `debug-mode` (the core's debug mode, the log's debug lines) and `timing-mode` (the core's timings). The core's
   * modes are the process's, every viewer's on the page: held while a host that set them lives, put back after the last.
   */
  readonly debug?: boolean;
  readonly timing?: boolean;
}

/** A structure load's modifiers (the URL's `assembly`, `all-models`). */
export interface StructHostLoadOptions {
  readonly assembly?: string;
  readonly hierarchy?: 'default' | 'model' | 'all-models';
}

/** One of v5's loading calls, as data (viewer › Hosts › Loads): what a URL, an attribute or a host's call loads. */
export type StructHostLoad =
  /** v5's `loadSnapshotFromUrl` (any of its types: the bytes tell), `setRemoteSnapshot` (`id` on the state server). */
  | { readonly kind: 'snapshot'; readonly url: string }
  | { readonly kind: 'snapshot-id'; readonly id: string }
  /** v5's `loadStructureFromUrl` and `loadUrl`: `data.load-url` (no format: detected). */
  | ({
      readonly kind: 'url';
      readonly url: string;
      readonly format?: string;
      readonly binary?: boolean;
    } & StructHostLoadOptions)
  /** v5's `loadMvsFromUrl`, `loadMvsData` (`.mvsx` data as bytes, or base64 text after `base64,`). */
  | { readonly kind: 'mvs'; readonly url: string; readonly format?: 'mvsj' | 'mvsx' }
  | { readonly kind: 'mvs-data'; readonly data: string | Uint8Array; readonly format?: 'mvsj' | 'mvsx' }
  /** v5's `loadPdb`, `loadPdbIhm`, `loadAlphaFoldDb`, `loadModelArchive`: `data.load-entry`. */
  | ({ readonly kind: 'entry'; readonly source: string; readonly ids: readonly string[] } & StructHostLoadOptions)
  /** v5's `loadEmdb` (the EMD density server, `emdbProvider`'s): `data.load-volume`. */
  | { readonly kind: 'emdb'; readonly id: string; readonly detail?: number };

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
  if (o.backgroundColor !== undefined) look.background = { color: o.backgroundColor };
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

/** `spec` with the options' layout, theme and splash over it. */
export function hostViewerSpec(spec: StructViewerSpec, o: StructHostOptions): StructViewerSpec {
  return {
    ...spec,
    ...(o.embedded ? { layout: { ...spec.layout, mode: 'embedded' } } : {}),
    ...(o.theme ? { theme: o.theme } : {}),
    ...(o.splash !== undefined ? { splash: o.splash } : {}),
    // a host's background is the look's: the theme no longer picks the canvas's
    ...(o.backgroundColor !== undefined ? { backgroundFollowsTheme: false } : {}),
  };
}

/** The page's canvas host with the options' backend and caveat (the device settings' at attach otherwise). */
export function hostCanvasHost(o: StructHostOptions): (element: HTMLElement, device: DomCanvasOptions) => CanvasHost {
  return (element, device) =>
    domCanvasHost(element, {
      ...device,
      // v5's `webgl` (WebGL2, then WebGL1) is not a device choice: the option's own
      ...(o.graphicsBackend === 'webgl' ? { backend: 'webgl' } : {}),
      // v5's default: off, a slow (software) context refused
      failIfMajorPerformanceCaveat: !(o.allowMajorPerformanceCaveat ?? false),
    });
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
  if (o.panel !== undefined || controls !== undefined)
    await run.run(
      'view.set-layout',
      { ...(o.panel !== undefined ? { panel: o.panel } : {}), ...(controls ? { controls } : {}) },
      Host,
    );
  if (o.expanded) await run.run('view.expand', { on: true }, Host);
  return release;
}

const modifiers = (l: StructHostLoadOptions) => ({
  ...(l.assembly ? { assembly: l.assembly } : {}),
  ...(l.hierarchy ? { hierarchy: l.hierarchy } : {}),
});

/** `mvsx` data given as text: base64 after `base64,` (v5's `loadMvsData`). */
function mvsData(data: string | Uint8Array, format: 'mvsj' | 'mvsx' | undefined): string | Uint8Array {
  if (typeof data !== 'string' || format !== 'mvsx') return data;
  const b64 = data.startsWith('base64,') ? data.slice(7) : data;
  let bytes: string;
  try {
    bytes = atob(b64);
  } catch {
    throw new Error('mvs-data is not base64 (an .mvsx as text is base64 after "base64,")');
  }
  return Uint8Array.from(bytes, (c) => c.charCodeAt(0));
}

/** The command and args of one load (exported for the URL's table test). */
export function hostLoadCommand(
  load: StructHostLoad,
  o: Pick<StructHostOptions, 'emdbProvider' | 'stateServer'> = {},
): { readonly command: string; readonly args: object } {
  switch (load.kind) {
    case 'snapshot':
      return { command: 'session.open', args: { url: load.url } };
    case 'snapshot-id':
      return {
        command: 'session.open',
        args: { url: `${o.stateServer ?? DefaultStateServer}/get/${encodeURIComponent(load.id)}` },
      };
    case 'url':
      return {
        command: 'data.load-url',
        args: {
          url: load.url,
          ...(load.format ? { format: load.format } : {}),
          ...(load.binary !== undefined ? { binary: load.binary } : {}),
          ...modifiers(load),
        },
      };
    case 'mvs':
      return { command: 'data.load-mvs', args: { url: load.url } };
    case 'mvs-data':
      return { command: 'data.load-mvs', args: { data: mvsData(load.data, load.format) } };
    case 'entry':
      return { command: 'data.load-entry', args: { source: load.source, ids: load.ids, ...modifiers(load) } };
    case 'emdb':
      return {
        command: 'data.load-volume',
        args: {
          source: 'pdb-emd-ds',
          id: load.id,
          ...(o.emdbProvider ? { provider: o.emdbProvider } : {}),
          ...(load.detail !== undefined ? { detail: load.detail } : {}),
        },
      };
  }
}

/**
 * Runs the loads in their order (F-URL-1), each as `origin` (`url` from the URL, `host` from a host's call), one after
 * the other; a failure is the status line's and the next still runs. The results, in order.
 */
export async function runHostLoads(
  plugin: StructPlugin,
  loads: readonly StructHostLoad[],
  options: Pick<StructHostOptions, 'emdbProvider' | 'stateServer'> & { readonly origin?: 'url' | 'host' } = {},
): Promise<StructResult[]> {
  const results: StructResult[] = [];
  for (const load of loads) {
    // one load's error is its own (bad base64, a run that throws): said in the log, the next still runs, never a reject
    try {
      const { command, args } = hostLoadCommand(load, options);
      results.push(
        await (plugin.commands as unknown as UntypedRun).run(command, args, { origin: options.origin ?? 'host' }),
      );
    } catch (e) {
      const message = `Could not load ${load.kind}: ${e instanceof Error ? e.message : String(e)}`;
      plugin.models.log.write({ text: message, kind: 'error', source: options.origin ?? 'host' });
      results.push({ ok: false, code: 'invalid', message });
    }
  }
  return results;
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
  /** Default the page's (`domCanvasHost` with the options'); `null` none (a test in jsdom). */
  readonly canvasHost?: ((element: HTMLElement, device: DomCanvasOptions) => CanvasHost) | null;
}

/** A viewer in a host's element (v5's `Viewer`): the plugin, the viewer, its loads, its disposal. */
export interface StructViewerHost {
  readonly plugin: StructPlugin;
  readonly viewer: StructViewer;
  readonly options: StructHostOptions;
  /** The init's loads, run after creation (resolved when they ran). */
  readonly loaded: Promise<readonly StructResult[]>;
  /** v5's loading calls: loads in order, as the host's. */
  load(...loads: StructHostLoad[]): Promise<readonly StructResult[]>;
  /**
   * Loads in order as `origin`: `url` for what a page's markup or a link names (the custom element's attributes, the
   * URL), read under that origin's policy (an embedding's hosts list, no private network); `host` for the host's code.
   */
  loadAs(origin: 'url' | 'host', ...loads: StructHostLoad[]): Promise<readonly StructResult[]>;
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
      canvasHost ? { canvasHost } : {},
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
  const loadAs = (origin: 'url' | 'host', ...loads: StructHostLoad[]) => runHostLoads(plugin, loads, { ...o, origin });
  const load = (...loads: StructHostLoad[]) => loadAs('host', ...loads);
  return {
    plugin,
    viewer,
    options: o,
    loaded: load(...(init.loads ?? [])),
    load,
    loadAs,
    dispose() {
      disposed ??= (async () => {
        await viewer.dispose();
        await plugin.dispose();
        releaseModes();
      })();
      return disposed;
    },
  };
}

const Host = { origin: 'host' } as const;

interface UntypedRun {
  run(id: string, args: object, options: { origin: 'url' | 'host' }): Promise<StructResult>;
}
