/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The extensions' Storybook entries (`Struct*/Viewer/Extensions/<Name>`): one record each of what the app composes for
// the extension (its plugin part, its viewer part) and what the entry's stories must find composed (commands, formats,
// places). The stories compose from here and the headless twin (`_test/extension-entries.test.ts`) checks the same
// records on a plugin, so a story cannot lose its extension silently. Parts are the app's (`apps/struct-viewer`'s
// composition), lazy where the app's are.

import { AssemblySymmetry } from '@molstar/assembly-symmetry-extension/struct-plugin';
import { AssemblySymmetryViews } from '@molstar/assembly-symmetry-extension/struct-viewer';
import { Anvil } from '@molstar/anvil-extension/struct-plugin';
import { AnvilViews } from '@molstar/anvil-extension/struct-viewer';
import { Backgrounds } from '@molstar/backgrounds-extension/struct-plugin';
import { CommandLanguage } from '@molstar/command-language-extension/struct-plugin';
import { CommandLanguageViews } from '@molstar/command-language-extension/struct-viewer';
import { DebugHelpers } from '@molstar/debug-helpers-extension/struct-plugin';
import { DebugHelpersViews } from '@molstar/debug-helpers-extension/struct-viewer';
import { Dnatco } from '@molstar/dnatco-extension/struct-plugin';
import { G3d } from '@molstar/g3d-extension/struct-plugin';
import { GeometryExport } from '@molstar/geo-export-extension/struct';
import { Kinemage } from '@molstar/kinemage-extension/struct-plugin';
import { KinemageViews } from '@molstar/kinemage-extension/struct-viewer';
import { ModelArchive } from '@molstar/model-archive-extension/struct-plugin';
import { ModelArchiveViews } from '@molstar/model-archive-extension/struct-viewer';
import { PDBe } from '@molstar/pdbe-extension/struct-plugin';
import { Rcsb } from '@molstar/rcsb-extension/struct-plugin';
import { SbNcbr } from '@molstar/sb-ncbr-extension/struct-plugin';
import { SbNcbrViews } from '@molstar/sb-ncbr-extension/struct-viewer';
import type { LazyStructExtension, StructExtension } from '@molstar/struct-plugin';
import type { LazyStructViewerExtension, StructViewerExtension } from '@molstar/struct-viewer';
import { VideoExport } from '@molstar/video-export-extension/struct-plugin';
import { VideoExportViews } from '@molstar/video-export-extension/struct-viewer';
import { Wwpdb } from '@molstar/wwpdb-extension/struct-plugin';
import { Zenodo } from '@molstar/zenodo-extension/struct-plugin';
import { ZenodoViews } from '@molstar/zenodo-extension/struct-viewer';

/** What an entry's stories need composed: the twin asserts each on a plugin made from the entry. */
export interface ExtensionEntry {
  /** The sidebar name: `Viewer/Extensions/<name>`. */
  readonly name: string;
  /** The extension's id (its plugin part's). */
  readonly id: string;
  readonly plugin: StructExtension | LazyStructExtension;
  readonly viewer?: StructViewerExtension | LazyStructViewerExtension;
  /** Commands the plugin must know (a stub's declared ones, before the part loads). */
  readonly commands?: readonly string[];
  /** Places the viewer part declares (a stub's, or a loaded part's). */
  readonly places?: readonly string[];
}

export const ExtensionEntries = {
  anvil: {
    name: 'ANVIL',
    id: 'anvil',
    plugin: Anvil,
    viewer: AnvilViews,
    commands: ['anvil.show', 'anvil.info'],
    places: ['scene-other-row'],
  },
  assemblySymmetry: {
    name: 'Assembly symmetry',
    id: 'assembly-symmetry',
    plugin: AssemblySymmetry,
    viewer: AssemblySymmetryViews,
    places: ['scene-other-row'],
  },
  backgrounds: { name: 'Backgrounds', id: 'backgrounds', plugin: Backgrounds },
  commandLanguage: {
    name: 'Console',
    id: 'command-language',
    plugin: CommandLanguage,
    viewer: CommandLanguageViews,
  },
  debugHelpers: {
    name: 'Debug helpers',
    id: 'debug-helpers',
    plugin: DebugHelpers,
    viewer: DebugHelpersViews,
    commands: ['debug-helpers.set'],
    places: ['settings-section'],
  },
  dnatco: { name: 'DNATCO', id: 'dnatco', plugin: Dnatco, commands: ['dnatco.show', 'dnatco.hide'] },
  g3d: { name: 'G3D', id: 'g3d', plugin: G3d },
  geoExport: { name: 'Geometry export', id: 'geo-export', plugin: GeometryExport },
  kinemage: {
    name: 'Kinemage',
    id: 'kinemage',
    plugin: Kinemage,
    viewer: KinemageViews,
    commands: ['kinemage.go-to-view', 'kinemage.next-frame', 'kinemage.set-master', 'kinemage.set-group'],
    places: ['rail-tab'],
  },
  modelArchive: {
    name: 'PAE',
    id: 'model-archive',
    plugin: ModelArchive,
    viewer: ModelArchiveViews,
    commands: ['pae.fetch', 'pae.show'],
    places: ['stage-pane', 'scene-other-row'],
  },
  modelArchiveQuality: {
    name: 'Model Archive quality',
    id: 'model-archive',
    plugin: ModelArchive,
    commands: ['pae.fetch'],
  },
  pdbe: {
    name: 'PDBe',
    id: 'pdbe',
    plugin: PDBe,
    commands: ['pdbe.preferred-assembly', 'pdbe.domains'],
  },
  rcsb: {
    name: 'RCSB',
    id: 'rcsb',
    plugin: Rcsb,
    commands: ['rcsb.show-clashes', 'rcsb.select-clashes'],
  },
  sbNcbr: {
    name: 'SB NCBR',
    id: 'sb-ncbr',
    plugin: SbNcbr,
    viewer: SbNcbrViews,
    commands: ['sb-ncbr.load-tunnels'],
    places: ['home-import', 'inspector-section'],
  },
  videoExport: { name: 'Video export', id: 'video-export', plugin: VideoExport, viewer: VideoExportViews },
  wwpdb: {
    name: 'wwPDB',
    id: 'wwpdb',
    plugin: Wwpdb,
    commands: ['wwpdb.connections', 'wwpdb.inspect-connection'],
  },
  zenodo: {
    name: 'Zenodo',
    id: 'zenodo',
    plugin: Zenodo,
    viewer: ZenodoViews,
    commands: ['zenodo.list', 'zenodo.load'],
    places: ['home-import'],
  },
} as const satisfies Record<string, ExtensionEntry>;

export type ExtensionKey = keyof typeof ExtensionEntries;
