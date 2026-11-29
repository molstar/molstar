/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The composition root (viewer › The app): the default plugin spec, the page's ports and the default viewer
// spec, with the URL's options. The app is a composition, never a place for features: anything it does a host can do
// with the same calls. Tested headless (`_test/compose.test.ts`).

import {
  type CanvasHost,
  createStructPlugin,
  type StructPlugin,
  type StructPluginOptions,
  type StructPluginSpec,
} from '@molstar/struct-plugin';
import { AssemblySymmetry } from '@molstar/assembly-symmetry-extension/struct-plugin';
import { AssemblySymmetryViews } from '@molstar/assembly-symmetry-extension/struct-viewer';
import { CommandLanguage } from '@molstar/command-language-extension/struct-plugin';
import { CommandLanguageViews } from '@molstar/command-language-extension/struct-viewer';
import { GeometryExport } from '@molstar/geo-export-extension/struct';
import { ModelArchive } from '@molstar/model-archive-extension/struct-plugin';
import { ModelArchiveViews } from '@molstar/model-archive-extension/struct-viewer';
import { VideoExport } from '@molstar/video-export-extension/struct-plugin';
import { VideoExportViews } from '@molstar/video-export-extension/struct-viewer';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import {
  createStructViewer,
  DefaultStructViewerSpec,
  domCanvasHost,
  domPorts,
  type StructViewer,
  type StructViewerSpec,
} from '@molstar/struct-viewer';
import { readUrlOptions, runUrlLoads, type UrlOptions } from './url.js';

/**
 * The app's plugin spec: the default one, on the app's read policy (plugin › Security › Defaults: `app`), with the
 * geometry export (the geo-export extension's `export.geometry`, its exporters loaded at the first export) and the
 * assembly symmetry, the command language, Model Archive and video export (lazy: their stubs only until first use).
 */
export function appPluginSpec(): StructPluginSpec {
  const spec = DefaultStructPluginSpec();
  return {
    ...spec,
    extensions: [
      ...(spec.extensions ?? []),
      GeometryExport,
      AssemblySymmetry,
      CommandLanguage,
      ModelArchive,
      VideoExport,
    ],
    config: { security: { host: 'app' } },
  };
}

/** The app's ports: the page's, and its persistence key (the layout and the preferences are the app's to keep). */
export function appPorts(): StructPluginOptions {
  return { ...domPorts(), persistKey: 'struct-viewer' };
}

/** The app's viewer spec: the default one with the extensions' viewer parts, embedded by the URL's option only. */
export function appViewerSpec(url: UrlOptions): StructViewerSpec {
  const base = DefaultStructViewerSpec();
  const extensions = [
    ...(base.extensions ?? []),
    AssemblySymmetryViews,
    CommandLanguageViews,
    ModelArchiveViews,
    VideoExportViews,
  ];
  const spec = { ...base, extensions };
  return url.embedded ? { ...spec, layout: { ...spec.layout, mode: 'embedded' } } : spec;
}

export interface ComposeOptions {
  /** Ports a test swaps (the fixture assets, a manual clock); default the page's. */
  readonly ports?: StructPluginOptions;
  /** The canvas host for the stage; default the page's (`domCanvasHost`), `null` none (a test in jsdom). */
  readonly canvasHost?: ((element: HTMLElement) => CanvasHost) | null;
}

/** The app in `element`: the plugin, the viewer over it, then the URL's loads (after ready). */
export async function composeApp(
  element: HTMLElement,
  search: string,
  options: ComposeOptions = {},
): Promise<{ plugin: StructPlugin; viewer: StructViewer; loaded: Promise<boolean> }> {
  const url = readUrlOptions(search);
  const plugin = await createStructPlugin(appPluginSpec(), options.ports ?? appPorts());
  try {
    const canvasHost = options.canvasHost === undefined ? domCanvasHost : options.canvasHost;
    const viewer = await createStructViewer(plugin, element, appViewerSpec(url), {
      ...(canvasHost ? { canvasHost } : {}),
    });
    return { plugin, viewer, loaded: runUrlLoads(plugin, url) };
  } catch (e) {
    await plugin.dispose();
    throw e;
  }
}
