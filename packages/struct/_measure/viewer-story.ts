/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The bundle entry of a story in a page (viewer › Hosts › A story in a page), measured by sizes.mjs.

import { MvsFeatures, ScenePluginSpec } from '@molstar/struct-plugin/mvs';
import { Audio } from '@molstar/struct-plugin/features/audio';
import { createStructCanvas } from '@molstar/struct-viewer/canvas';
import { createMarkdownHost } from '@molstar/struct-viewer/markdown';
import { NarrationBar, StoryPlaybackBar } from '@molstar/struct-viewer/story';
import { Markdown } from '@molstar/ui/components/markdown/markdown';
import { createElement as h, render } from '@molstar/ui/dom';

export async function show(element: HTMLElement, text: HTMLElement) {
  const { features } = ScenePluginSpec();
  const { plugin } = await createStructCanvas(element, { spec: { features: [...features, ...MvsFeatures, Audio] } });
  const host = createMarkdownHost(plugin, { images: 'policy' });
  render(() => [h(Markdown, { source: '', host }), h(NarrationBar, { plugin }), h(StoryPlaybackBar, { plugin })], text);
}
