/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `<mvs-story>` (`@molstar/mvs-stories`) in somebody's page: an article, a page of evening colors, a narrow column.

import '@molstar/mvs-stories';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { mvsStoryEntries } from '../support/mvs-stories.js';

/** The page's own sheet, as its author wrote it: nothing of it reaches into the story, nor the story's out. */
const Sheet = `
.article-page { background: #fff; color: #222; min-height: 100vh; }
.article-page[data-evening] { background: #14202b; color: #e8e2d4; --mvs-story-accent: #f2b880; }
.article-page article { max-width: 860px; margin: 0 auto; padding: 48px 24px; font: 18px/1.6 Georgia, serif; }
.article-page[data-narrow] article { max-width: 360px; }
.article-page a { color: #1a5a9e; }
.article-page[data-evening] a { color: #f2b880; }
.article-page h1 { font-size: 36px; line-height: 1.2; margin: 0 0 16px; }
.article-page button { border: 3px dashed red; }
.article-page figure { margin: 32px 0; }
.article-page figcaption { font-size: 15px; opacity: 0.7; margin-top: 8px; }`;

const meta: Meta = { title: 'Embedding/A story in an article', parameters: { layout: 'fullscreen' } };
export default meta;

const article = (name: string, marks: string, id = 'tata'): StoryObj => ({
  name,
  render: () => {
    const page = document.createElement('div');
    page.innerHTML = `<style>${Sheet}</style><div class="article-page" ${marks}><article>
<h1>Where a gene begins</h1>
<p>Before a gene is read, something has to find its first letter. In our cells that is the work of a small protein
shaped like a saddle, which sits on the DNA and bends it.</p>
<figure><mvs-story><a href="https://molstar.org/mol-view-spec/">What a MolViewSpec story is</a></mvs-story>
<figcaption>Turn it, and go through the steps with the arrows under the text.</figcaption></figure>
<p>The bend is what the rest of the machinery looks for.</p></article></div>`;
    page.querySelector('mvs-story')!.story = mvsStoryEntries()
      .find((s) => s.id === id)!
      .buildStory();
    return page;
  },
});

/** In an article's column: the page's ground and font. */
export const InAnArticle = article('In an article', '');
/** A dark page: the story is dark by the text around it, its accent the page's. */
export const Evening = article('In a dark page', 'data-evening');
/** In a narrow column: the text under the scene, one menu. */
export const Narrow = article('In a narrow column', 'data-narrow');
