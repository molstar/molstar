/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The composition root (viewer › The app): the default plugin spec, the page's ports and the default viewer
// spec, with the URL's options. The app is a composition, never a place for features: anything it does a host can do
// with the same calls (the theme kept in `localStorage` is the page's). Tested headless (`_test/compose.test.ts`).

import {
  createStructPlugin,
  type StructPlugin,
  type StructPluginOptions,
  type StructPluginSpec,
} from '@molstar/struct-plugin';
import type { PersistKeep } from '@molstar/struct-plugin/persistence/stores';
import { Anvil } from '@molstar/anvil-extension/struct-plugin';
import { AnvilViews } from '@molstar/anvil-extension/struct-viewer';
import { AssemblySymmetry } from '@molstar/assembly-symmetry-extension/struct-plugin';
import { AssemblySymmetryViews } from '@molstar/assembly-symmetry-extension/struct-viewer';
import { Backgrounds } from '@molstar/backgrounds-extension/struct-plugin';
import { CommandLanguage } from '@molstar/command-language-extension/struct-plugin';
import { CommandLanguageViews } from '@molstar/command-language-extension/struct-viewer';
import { DebugHelpers } from '@molstar/debug-helpers-extension/struct-plugin';
import { DebugHelpersViews } from '@molstar/debug-helpers-extension/struct-viewer';
import { Dnatco } from '@molstar/dnatco-extension/struct-plugin';
import { G3d } from '@molstar/g3d-extension/struct-plugin';
import { AppExport } from '@molstar/app-builder-extension/struct-plugin';
import { AppExportViews } from '@molstar/app-builder-extension/struct-viewer';
import { GeometryExport } from '@molstar/geo-export-extension/struct';
import { Kinemage } from '@molstar/kinemage-extension/struct-plugin';
import { KinemageViews } from '@molstar/kinemage-extension/struct-viewer';
import { ModelArchive } from '@molstar/model-archive-extension/struct-plugin';
import { ModelArchiveViews } from '@molstar/model-archive-extension/struct-viewer';
import { PDBe } from '@molstar/pdbe-extension/struct-plugin';
import { Rcsb } from '@molstar/rcsb-extension/struct-plugin';
import { SbNcbr } from '@molstar/sb-ncbr-extension/struct-plugin';
import { SbNcbrViews } from '@molstar/sb-ncbr-extension/struct-viewer';
import { VideoExport } from '@molstar/video-export-extension/struct-plugin';
import { VideoExportViews } from '@molstar/video-export-extension/struct-viewer';
import { Wwpdb } from '@molstar/wwpdb-extension/struct-plugin';
import { Zenodo } from '@molstar/zenodo-extension/struct-plugin';
import { ZenodoViews } from '@molstar/zenodo-extension/struct-viewer';
import { Canvas } from '@molstar/struct-plugin';
import { AllLazyBackends } from '@molstar/struct-plugin/features/canvas/backends/lazy';
import { OcclusionPart } from '@molstar/struct-plugin/features/canvas/parts/occlusion';
import { BloomPart } from '@molstar/struct-plugin/features/canvas/parts/bloom';
import { AntialiasingPart } from '@molstar/struct-plugin/features/canvas/parts/antialiasing';
import { WboitPart } from '@molstar/struct-plugin/features/canvas/parts/wboit';
import { ToneMappingPart } from '@molstar/struct-plugin/features/canvas/parts/tone-mapping';
import { VolumePart } from '@molstar/struct-plugin/features/canvas/parts/volume';
import { MultiSamplePart } from '@molstar/struct-plugin/features/canvas/parts/multi-sample';
import {
  LazyClipGhost,
  LazyDepthOfField,
  LazyDpoit,
  LazyGlowLight,
  LazyIllumination,
  LazyOutline,
  LazyShadow,
  LazySharpening,
} from '@molstar/struct-plugin/features/canvas/parts/lazy';
import { Sequence } from '@molstar/struct-plugin/features/sequence';
import { FilesPart } from '@molstar/struct-plugin/features/sequence/parts/files';
import { AllLazySequenceParts } from '@molstar/struct-plugin/features/sequence/parts/lazy';
import { FullStructPluginSpec } from '@molstar/struct-plugin/spec-full';
import { State } from '@molstar/core/reactive';
import {
  browserStorage,
  createStructViewer,
  DefaultStructViewerSpec,
  domPorts,
  pickedTheme,
  type StructViewer,
  type StructViewerSpec,
} from '@molstar/struct-viewer';
import { setPageReload } from '@molstar/ui/components/content/page-reload';
import { ThemeLabels, type ThemeStorage, themeStore, type ThemeStore } from '@molstar/ui/styles/theme';
import {
  applyHostOptions,
  createStructViewerHost,
  hostCanvasHost,
  hostPluginSpec,
  hostViewerSpec,
  type StructViewerHost,
  type StructViewerHostInit,
} from '@molstar/struct-viewer/host';
import type { CanvasHostMaker } from '@molstar/struct-viewer';
import { defineStructViewerElement } from '@molstar/struct-viewer/element';
import { AppReload, fetchSessionCode, type ReloadPage, thisPage } from './reload.js';
import { readUrlOptions, reportUrl, runUrlLoads, type UrlOptions } from './url.js';

/** The canvas's parts: what the first picture draws with in the start, the rest fetched when it is turned on. */
const AppCanvas = Canvas.with({
  // WebGPU where it has WebGL2's features, else WebGL: fetched as it is tried
  backends: AllLazyBackends,
  parts: [
    OcclusionPart,
    BloomPart,
    AntialiasingPart,
    WboitPart,
    VolumePart,
    MultiSamplePart,
    LazyOutline,
    LazyShadow,
    LazyGlowLight,
    LazyDepthOfField,
    ToneMappingPart,
    LazySharpening,
    LazyDpoit,
    LazyClipGhost,
    LazyIllumination,
  ],
});

/** The look's secondary mark tone in the app (red; the engine's default is a brown). */
const MarkSecondaryColor = 0xe5001a;

export interface AppPluginOptions {
  /**
   * The folder, from the page, with Mol*'s files for an exported page (`scripts/deploy.js` puts it beside the app); none:
   * jsDelivr, at this version (an embedding: what is beside its page is its host's).
   */
  readonly pageFiles?: string;
}

/**
 * The app's plugin spec: the default one, on the app's read policy (plugin › Security › Defaults: `app`), with the
 * geometry export (the geo-export extension's `export.geometry`, its exporters loaded at the first export), the
 * backgrounds (v5's styles: names and addresses), and the assembly symmetry, the command language, Model Archive, video
 * export, the web page export, the debug helpers, PDBe, RCSB, wwPDB, Zenodo, G3D, ANVIL, DNATCO, SB NCBR and Kinemage (lazy: their stubs only
 * until first use).
 */
export function appPluginSpec(options: AppPluginOptions = {}): StructPluginSpec {
  const spec = FullStructPluginSpec(AppCanvas, Sequence.with({ parts: [FilesPart, ...AllLazySequenceParts] }));
  return {
    ...spec,
    extensions: [
      ...(spec.extensions ?? []),
      GeometryExport,
      AssemblySymmetry,
      CommandLanguage,
      ModelArchive,
      VideoExport,
      AppExport.with(options.pageFiles === undefined ? {} : { runtime: options.pageFiles }),
      Backgrounds,
      DebugHelpers,
      PDBe,
      Rcsb,
      Wwpdb,
      Zenodo,
      G3d,
      Anvil,
      Dnatco,
      SbNcbr,
      Kinemage,
    ],
    config: {
      security: { host: 'app' },
      // the box's two tones apart from the select's green, the highlight's pink and pLDDT's bands (the engine's brown
      // read olive where it was mixed in over them)
      canvas: { lookDefaults: { marking: { markSecondaryColor: MarkSecondaryColor } } },
    },
  };
}

/**
 * The app's ports: the page's, the browser's storage and the app's key in it (what is kept there is the plugin's
 * `config.persist.keep`: the settings and the layout). An embedded viewer keeps nothing: several sit on one page.
 */
export function appPorts(url: Partial<Pick<UrlOptions, 'embedded'>> = {}): StructPluginOptions {
  return url.embedded ? domPorts() : { ...domPorts(), storage: browserStorage(), persistKey: 'struct-viewer' };
}

/**
 * The app's viewer spec: the default one with the extensions' viewer parts, embedded by the URL's option only. The
 * theme the browser kept is the person's pick, not the spec's (`composeApp`), so forgetting it shows the spec's again.
 */
export function appViewerSpec(url: Pick<UrlOptions, 'embedded'>): StructViewerSpec {
  const spec = appViewerParts();
  return url.embedded ? { ...spec, layout: { ...spec.layout, mode: 'embedded' } } : spec;
}

/** The default viewer spec with the extensions' viewer parts: what every host of the app's composition shows. */
export function appViewerParts(): StructViewerSpec {
  const base = DefaultStructViewerSpec();
  const extensions = [
    ...(base.extensions ?? []),
    AssemblySymmetryViews,
    CommandLanguageViews,
    DebugHelpersViews,
    ModelArchiveViews,
    VideoExportViews,
    AppExportViews,
    ZenodoViews,
    AnvilViews,
    SbNcbrViews,
    KinemageViews,
  ];
  // Struct* is beta until people have tested it (the viewer's `badge`: Home's heading and Help show it)
  return { ...base, extensions, badge: 'Beta' };
}

/**
 * The app's embedding call (viewer › Hosts › Embedding; v5's `molstar.Viewer.create(elementOrId, options)`): the app's
 * composition in a host's element, sized by it, with v5's options and loads. It keeps nothing (no persist key, no kept
 * theme), so several sit on one page; `dispose` leaves nothing of it.
 */
export function createViewer(
  target: HTMLElement | string,
  init: Omit<StructViewerHostInit, 'pluginSpec' | 'viewerSpec'> = {},
): Promise<StructViewerHost> {
  return createStructViewerHost(target, { ...init, pluginSpec: appPluginSpec(), viewerSpec: appViewerParts() });
}

/**
 * Where a browser keeps the person's theme (`localStorage`): the page reads this key in an inline script before its
 * first paint (`index.html`), so the two agree on this key and on `data-msui-theme`.
 */
export const ThemeStorageKey = 'struct-viewer/theme';

export interface ComposeOptions extends AppPluginOptions {
  /** Ports a test swaps (the fixture assets, a manual clock); default the page's. */
  readonly ports?: StructPluginOptions;
  /** The canvas host for the stage; default the page's (`domCanvasHost`), `null` none (a test in jsdom). */
  readonly canvasHost?: CanvasHostMaker | null;
  /**
   * What the browser keeps, over the default (`config.persist.keep`: the settings and the layout, nothing of the scene);
   * without `layout` not the theme either.
   */
  readonly keep?: Partial<PersistKeep>;
  /** Where the theme is kept; default the page's `localStorage` (a test's own). */
  readonly themeStorage?: ThemeStorage;
  /** What Reload reloads and keeps the scene in; default the page (viewer › The app › Reload). */
  readonly page?: ReloadPage;
}

type KeptItem = StructViewer['kept']['value'][number];

/**
 * Keeps the person's theme in the browser (unless `keep` is off: a theme the URL gave), tells the viewer what it keeps
 * (`kept`: Settings' Storage lists "Theme · Dark", its Forget clears the key and the person's pick, so the spec's theme
 * shows) and keeps the page's root in step with the theme shown (what body-mounted menus read; the early script's
 * values until the viewer is up): all stop with the viewer.
 */
function followTheme(viewer: StructViewer, store: ThemeStore, keep: boolean, kept: State<readonly KeptItem[]>) {
  const root = document.documentElement;
  const sync = (t: string) => {
    root.setAttribute('data-msui-theme', t);
    root.style.background = 'var(--msui-bg)';
  };
  sync(viewer.theme.value);
  const sub = viewer.theme.subscribe(sync);
  const picked = pickedTheme(viewer.plugin);
  const stopKeep = keep ? store.follow(picked) : () => {};
  const forget = async () => {
    store.forget();
    await viewer.plugin.commands.run(
      'settings.set',
      { area: 'layout', values: { theme: undefined } },
      { origin: 'person' },
    );
    list();
  };
  const list = () => {
    const t = store.read();
    kept.set(t ? [{ name: 'Theme', value: ThemeLabels[t], forget }] : []);
  };
  list();
  // after the keeping (subscribed first): what is kept now
  const listed = picked.subscribe((t) => {
    // the layout forgotten or read again without one (another tab's Forget): this key would bring it back
    if (keep && !t) store.forget();
    list();
  });
  const dispose = viewer.dispose;
  viewer.dispose = async () => {
    sub.unsubscribe();
    listed.unsubscribe();
    stopKeep();
    await dispose.call(viewer);
  };
}

/**
 * The app in `element`: the plugin and the viewer with the URL's options over the app's specs (viewer › Hosts ›
 * Parameters), what the URL said that was not read in the log, then the URL's loads (after ready).
 */
export async function composeApp(
  element: HTMLElement,
  search: string,
  options: ComposeOptions = {},
): Promise<{ plugin: StructPlugin; viewer: StructViewer; loaded: Promise<boolean> }> {
  const url = readUrlOptions(search);
  const base = appPluginSpec(options);
  const pluginSpec: StructPluginSpec = options.keep
    ? { ...base, config: { ...base.config, persist: { ...base.config?.persist, keep: options.keep } } }
    : base;
  const plugin = await createStructPlugin(hostPluginSpec(pluginSpec, url.options), options.ports ?? appPorts(url));
  // the theme is the layout's, kept beside it for the first paint
  const keepsTheme = !url.embedded && plugin.config.persist.keep.layout;
  // (a test's jsdom has no marks)
  performance.mark?.('struct-viewer:plugin');
  const store = themeStore(ThemeStorageKey, options.themeStorage);
  // one kept before would still be painted first, by the page's early script
  if (!url.embedded && !keepsTheme) store.forget();
  let viewer: StructViewer | undefined;
  // an embedded viewer's page is another's to reload
  const page = url.embedded ? undefined : (options.page ?? thisPage());
  const reload = page && new AppReload(page);
  try {
    // the theme the browser kept is the person's pick (the page's inline script has set the same one before the first
    // paint); a theme the URL names is this visit's, over it; an embedded viewer neither reads nor writes the key
    const stored = !keepsTheme || url.options.theme ? undefined : store.read();
    if (stored) await plugin.commands.run('settings.set', { area: 'layout', values: { theme: stored } });
    const kept = new State<readonly KeptItem[]>([]);
    const canvasHost = options.canvasHost === undefined ? hostCanvasHost(url.options) : options.canvasHost;
    // the page is the app's: its first field takes the focus at start
    const spec = { ...hostViewerSpec(appViewerSpec(url), url.options), autofocus: !url.embedded };
    viewer = await createStructViewer(plugin, element, spec, {
      ...(canvasHost ? { canvasHost } : {}),
      loadsLater: !!reload?.hasScene || url.loads.length > 0,
      ...(url.embedded ? {} : { kept }),
    });
    // when the canvas is there, which the viewer does not wait for: read by `packages/struct/_measure/load.mjs`
    plugin.canvas.subscribe((c) => {
      if (c.status === 'ready') performance.mark?.('struct-viewer:canvas');
    });
    // a theme the URL names is this visit's: the page follows it, the kept one stays as the person left it
    if (!url.embedded) followTheme(viewer, store, keepsTheme && !url.options.theme, kept);
    const { status } = viewer;
    let stopFetch: (() => void) | undefined;
    const releaseReload = reload && setPageReload(() => reload.run(plugin, status));
    const releaseModes = await applyHostOptions(viewer, url.options);
    const dispose = viewer.dispose;
    viewer.dispose = async () => {
      await dispose.call(viewer);
      releaseModes();
      releaseReload?.();
      reload?.dispose();
      stopFetch?.();
    };
    reportUrl(plugin, url);
    const loaded = loadFirst(plugin, url, status, reload);
    if (page) stopFetch = fetchSessionCode(plugin, loaded);
    return { plugin, viewer, loaded };
  } catch (e) {
    await viewer?.dispose();
    await plugin.dispose();
    throw e;
  }
}

/**
 * Defines `<struct-viewer>` (or `tag`) over the app's composition (viewer › Hosts › The custom element): its attributes
 * the URL's parameters. Once a page; returns whether this call defined it.
 */
export function defineElement(tag?: string): boolean {
  return defineStructViewerElement({
    ...(tag ? { tag } : {}),
    defaultSpec: () => ({ plugin: appPluginSpec(), viewer: appViewerParts() }),
  });
}

/** The scene a reload left, in place of the URL's loads (it holds what they made); those where there is none. */
async function loadFirst(
  plugin: StructPlugin,
  url: UrlOptions,
  status: StructViewer['status'],
  reload: AppReload | undefined,
): Promise<boolean> {
  if (await reload?.open(plugin, status)) return true;
  try {
    return await runUrlLoads(plugin, url);
  } finally {
    reload?.tellUnused(status);
  }
}
