/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Streamed density in the scene (plugin › Volumes › Streaming › Nodes): the streaming's info cell is its structure's
// `density` node, in the structure's Other group; each channel's visual a `density-channel` node under it (the behavior
// cell between them is plumbing). Registered by the volume feature, so the minimal composition carries none of it.

import type { SceneKind } from '../../models/scene-types.js';

/** The engine's streaming transformers the kinds match. */
export const StreamingTransformers = {
  info: 'ms-plugin.create-volume-streaming-info',
  behavior: 'ms-plugin.create-volume-streaming-behavior',
  visual: 'ms-plugin.create-volume-streaming-visual',
} as const;

/** A channel's words: the engine's names (`2fo-fc`, `fo-fc(+ve)`, …) as people write them. */
export const ChannelLabels: Readonly<Record<string, string>> = {
  '2fo-fc': '2Fo-Fc',
  'fo-fc(+ve)': 'Fo-Fc(+ve)',
  'fo-fc(-ve)': 'Fo-Fc(−ve)',
  em: 'EM',
};

export const DensityKind: SceneKind = {
  kind: 'density',
  group: 'other',
  match: (c) => c.transformer === StreamingTransformers.info,
  parent: (c) => c.structureRef ?? 'skip-to-parent',
  label: () => 'Density',
};

export const DensityChannelKind: SceneKind = {
  kind: 'density-channel',
  match: (c) => c.transformer === StreamingTransformers.visual,
  parent: () => 'skip-to-parent',
  label: (c) => {
    const channel = (c.params as { channel?: string }).channel ?? '';
    return ChannelLabels[channel] ?? channel;
  },
};
