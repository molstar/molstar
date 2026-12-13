/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The box a story of the built viewer plays in: a helper of the stories, in a file of its own (a story file exports
// only stories: Storybook draws every export of one as a story).

/**
 * The story's box: the size it plays at, never wider than the pane (a 390 px phone in a 375 px pane would clip the
 * stage's right edge, its toolbar with it).
 */
export function viewerHostStyle(options: { width?: string; height?: string }): string {
  return `width: ${options.width ?? '100%'}; max-width: 100%; height: ${options.height ?? '720px'}; display: flex;`;
}
