/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createStructPlugin, MinimalStructPluginSpec } from '@molstar/struct-plugin';
import { Focus, Hover, Selection, Sequence } from '@molstar/struct-plugin/default';
import { FilesPart } from '@molstar/struct-plugin/features/sequence/parts/files';
import { PairsPart } from '@molstar/struct-plugin/features/sequence/parts/pairs';
import { RingsPart } from '@molstar/struct-plugin/features/sequence/parts/rings';
import { createStructViewer, DefaultStructViewerSpec, domCanvasHost, domPorts } from '@molstar/struct-viewer';
import { TargetsFormat } from './targets-format.js';

/** A viewer with the features this page uses: what is not named here is not in its file. */
export async function createViewer(element: HTMLElement) {
  // #region features
  const features = [
    ...MinimalStructPluginSpec().features!,
    Selection,
    Focus,
    Hover,
    // the sequence band draws letters and tracks; the rest is named: rings, the links across them, the
    // files that Seq* reads, and a format of this page's own
    Sequence.with({ parts: [RingsPart, PairsPart, FilesPart, TargetsFormat] }),
  ];
  // #endregion
  const plugin = await createStructPlugin({ features }, domPorts());
  const viewer = await createStructViewer(
    plugin,
    element,
    { ...DefaultStructViewerSpec(), theme: 'light' },
    { canvasHost: domCanvasHost },
  );
  // the picture first: the panels are a press away, on their rail
  await viewer.run('view.set-layout', { panel: 'collapsed' });
  return { plugin, viewer };
}
