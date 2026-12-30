/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StorybookConfig } from '@storybook/web-components-vite';
import remarkGfm from 'remark-gfm';
import { defaultClientConditions, mergeConfig } from 'vite';
import { monorepoRoot, packageRoot, StoryPackages } from '../packages.js';
import { packedAppPlugin } from './packed-app.js';
import { storyPreviewsPlugin } from './story-previews.js';

// The stories of every registered package (../packages.ts), under its group; by convention they sit in `_stories/`
// folders.
const config: StorybookConfig = {
  // Static files: the brand logo (manager.ts).
  staticDirs: ['../public'],
  stories: [
    // This folder's own pages (the top-level Introduction) and guides.
    '../src/**/*.@(mdx|stories.tsx)',
    ...StoryPackages.map((pkg) => ({
      directory: `../../${pkg.dir}/src`,
      files: '**/*.@(mdx|stories.ts|stories.tsx)',
      titlePrefix: pkg.group,
    })),
  ],
  addons: [
    // GitHub-flavored Markdown in MDX pages (tables, strikethrough, task lists).
    {
      name: '@storybook/addon-docs',
      options: { mdxPluginOptions: { mdxCompileOptions: { remarkPlugins: [remarkGfm] } } },
    },
    '@storybook/addon-a11y',
  ],
  framework: '@storybook/web-components-vite',
  viteFinal: (viteConfig) =>
    mergeConfig(viteConfig, {
      plugins: [
        storyPreviewsPlugin(StoryPackages),
        packedAppPlugin(),
        ...StoryPackages.flatMap((pkg) => pkg.plugins?.(packageRoot(pkg)) ?? []),
      ],
      resolve: {
        // Resolve workspace `@molstar/*` packages to source instead of built `lib/`.
        conditions: ['molstar-src', ...defaultClientConditions],
        // One React for the stories, the MDX pages and the docs blocks.
        dedupe: ['rxjs', 'react', 'react-dom'],
      },
      server: {
        fs: { allow: [monorepoRoot] },
      },
    }),
};

export default config;
