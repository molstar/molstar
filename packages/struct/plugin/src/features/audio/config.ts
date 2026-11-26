/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The descriptions' configuration (plugin › Markdown, Models › Audio): `config.markdown.*`.

export interface MarkdownConfig {
  markdown: {
    /** The largest audio a description's link plays, read whole through the policy: 32 MB. */
    maxAudioBytes: number;
  };
}

export function MarkdownConfigDefaults(): MarkdownConfig {
  return { markdown: { maxAudioBytes: 32 * 1024 * 1024 } };
}
