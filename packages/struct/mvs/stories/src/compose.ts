/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The composition: what draws and tells a story, and nothing of a viewer. Tested headless (`_test/compose.test.ts`).

import { createStructCanvas, type StructCanvas } from '@molstar/struct-viewer/canvas';
import type { StructPluginSpec } from '@molstar/struct-plugin';
import { Audio } from '@molstar/struct-plugin/features/audio';
import { sessionFeatures } from '@molstar/struct-plugin/session-scene';
import { StoryPluginSpec } from '@molstar/struct-plugin/story';
import { GeometryExport } from '@molstar/geo-export-extension/struct';
import { VideoExport } from '@molstar/video-export-extension/struct-plugin';

/** `embedded`: a part of somebody's page, which reads as such; `folders`: its story's, whose files are the page's own. */
export interface StoryPlace {
  readonly host?: 'app' | 'embedded';
  readonly folders?: readonly string[];
  /** The story is a saved session's, which may hold what no MolViewSpec document does. */
  readonly isSession?: boolean;
}

/**
 * The plugin: the canvas, the pointer's names, MolViewSpec, the steps, the narration; on an app's read policy
 * unless it is a part of a page. No
 * Selection, Focus nor Measure: a click changes nothing that the story did not say. A page that wants more has the
 * plugin.
 */
export function storyPluginSpec({ host = 'app', folders = [] }: StoryPlace = {}): StructPluginSpec {
  const { features, ...story } = StoryPluginSpec();
  // no axes and no scale bar: what a story measures, it says itself
  const cameraHelper = { axes: { name: 'off', params: {} }, scale: { name: 'off', params: {} } };
  return {
    ...story,
    features: [...features, Audio],
    // Export's, each a stub until it is pressed
    extensions: [GeometryExport, VideoExport],
    config: {
      security: { host, ...(folders.length ? { folders } : {}) },
      settings: { overrides: { device: { cameraHelper } } },
    },
  };
}

const withFeatures = (spec: StructPluginSpec, more: StructPluginSpec['features']): StructPluginSpec => ({
  ...spec,
  features: [...spec.features, ...more.filter((f) => !spec.features.some((own) => own.id === f.id))],
});

/** The scene in `element`: the page's color behind it until a story says its own. */
export const createStoryCanvas = async (element: HTMLElement, place?: StoryPlace): Promise<StructCanvas> =>
  createStructCanvas(element, {
    spec: withFeatures(storyPluginSpec(place), place?.isSession ? await sessionFeatures() : []),
    keys: true,
    // (the story's own: `Hover` in `view.tsx`)
    tooltip: false,
    // (in a page: what the page paints there)
    ...(place?.host === 'embedded' ? { scroll: 'page' as const } : { background: 'var(--msui-bg)' }),
    name: 'The scene of this step, in 3D',
  });
