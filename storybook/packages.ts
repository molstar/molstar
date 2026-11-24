/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import path from 'node:path';
import { fileURLToPath } from 'node:url';
import type { PluginOption } from 'vite';
// The Prism CSS generator, run as a Vite plugin (the Prism packages' `styles` scripts run the same file).
import { cssModulesPlugin, cssPackage } from '../packages/prism/ui/scripts/css.mjs';
import { preactFolderPlugin } from './.storybook/preact-folder.js';
import { seqstarFixtureFs } from '../packages/sequences/storybook/vite.js';
import { seqExampleFixtures } from '../packages/seq/storybook/vite.js';
// The UI's CSS generator, run as a Vite plugin (the package's `styles` script runs the same file).
import { cssModulesPlugin as uiCssModulesPlugin, cssPackage as uiCssPackage } from '../packages/ui/scripts/css.mjs';

export const monorepoRoot = fileURLToPath(new URL('..', import.meta.url));

/** A package whose stories Storybook shows. */
export interface StoryPackage {
  /** The package folder, relative to the repository root. Every `*.stories.ts(x)` and `*.mdx` under its `src/` is shown. */
  dir: string;
  /**
   * The sidebar group its stories go under (Storybook's `titlePrefix`), e.g. `Prism` for `Prism/Shell/…`; none when the
   * story titles already start with their group.
   */
  group?: string;
  /** Vite plugins its stories need (given the package's absolute path). */
  plugins?: (root: string) => PluginOption[];
  /**
   * A module of the package, relative to its folder, that exports `decorators`, the ones its stories need (and which
   * may import the global styles they rely on); it joins the preview. E.g. a decorator that mounts a story the web
   * components renderer cannot show.
   */
  preview?: string;
}

/** The packages Storybook collects stories from; register a package here to show its stories. */
export const StoryPackages: StoryPackage[] = [
  // Mol* UI (`@molstar/ui`): the foundations (tokens, alignment) and the runtime. Its preview module loads the
  // foundations' stylesheet and sets the toolbar's theme as `data-msui-theme`.
  {
    dir: 'packages/ui',
    group: 'UI',
    plugins: (root) => [uiCssModulesPlugin([uiCssPackage(root)])],
    preview: 'src/_stories/preview.ts',
  },
  {
    dir: 'packages/prism/ui',
    group: 'Prism',
    plugins: (root) => [cssModulesPlugin([cssPackage(root)]), preactFolderPlugin(root)],
  },
  // Built on prism-ui (the real viewer: Prism › Viewer; the assistant: Prism › Viewer › Assistant). Their CSS class names
  // carry the package prefix.
  {
    dir: 'packages/prism/viewer',
    group: 'Prism',
    plugins: (root) => [cssModulesPlugin([cssPackage(root, 'viewer')])],
  },
  // The app (`apps/prism-viewer`): the viewer as the app composes it, with Mol*'s extensions (Prism › Viewer › With
  // extensions).
  { dir: 'apps/prism-viewer', group: 'Prism' },
  // The MolViewSpec stories example's stories in the Prism viewer (Prism › Viewer › MVS stories).
  { dir: 'examples/mvs-stories', group: 'Prism' },
  {
    dir: 'packages/prism/assistant',
    group: 'Prism',
    plugins: (root) => [cssModulesPlugin([cssPackage(root, 'assistant')])],
  },
  // Seq*, the sequence viewer: React stories and MDX pages (`Seq*/…` titles). Its preview module mounts the stories with
  // `react-dom/client`; the Prism tokens the stories use are prism-ui's own (support/seqstar-styles.ts); its Vite plugin serves the test fixtures the stories compile cases from.
  {
    dir: 'packages/sequences/storybook',
    plugins: () => [seqstarFixtureFs()],
    preview: 'src/preview.ts',
  },
  // Struct*, the structure viewer (packages/struct): its design mocks (Struct*/Viewer/Design/Mocks/…), on @molstar/ui
  // (the same theme decorator as the UI group).
  {
    dir: 'packages/struct/storybook',
    group: 'Struct*',
    preview: 'src/_stories/preview.ts',
  },
  // Seq* (next), the new implementation in packages/seq: its docs pages and examples, on @molstar/ui (the same theme
  // decorator as the UI group). Temporary group name until it replaces Seq*.
  {
    dir: 'packages/seq/storybook',
    group: 'Seq* (next)',
    // Serves packages/seq/examples/fixtures at /fixtures/, as the views' specs name them.
    plugins: () => [seqExampleFixtures()],
    preview: 'src/_stories/preview.ts',
  },
];

export function packageRoot(pkg: StoryPackage) {
  return path.join(monorepoRoot, pkg.dir);
}
