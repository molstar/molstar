/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A story's own styles: its layout, over the tokens of `@molstar/ui`. Laid out by its own box, not the window's, so a
// story in an `iframe` is a page of that size. `index.html`'s first paint has the same two shapes.

import { defineStyles } from '@molstar/ui/styles/registry';

/** A tall page: the scene over the text, the steps at the foot, under the thumb. A part of a page sooner than a page. */
const tall = (where: string) => `@container ${where} {
    .stories-grid {
      grid-template: 44% minmax(0, 1fr) / minmax(0, 1fr);
    }
    .stories-text {
      box-shadow: inset 0 1px var(--msui-line);
    }
    .stories-header {
      height: 44px;
      padding-inline: var(--msui-space-4) var(--msui-space-2);
    }
    .stories-body {
      padding: 0 var(--msui-space-4) var(--msui-space-4);
    }
    .stories-foot {
      padding: var(--msui-space-1) var(--msui-space-2) max(var(--msui-space-1), env(safe-area-inset-bottom));
    }
    .stories-foot section:not(:has([data-grow])) {
      justify-content: center;
    }
    .stories-page[data-layout='both'] .stories-status {
      bottom: var(--msui-space-2);
    }
  }`;

/** Controls for a finger. */
const fingers = `.stories-tools button,
    .stories-header button {
      --msui-touch-target: 44px;
    }
    .stories-panel {
      --msui-row: 44px;
      --msui-touch-target: 44px;
    }`;

defineStyles(
  'mvs-stories/story',
  `@layer msui.components {
  .stories-page {
    --stories-text: clamp(340px, 36cqw, 560px);
    position: relative;
    container: stories / size;
    height: 100%;
    min-height: 0;
    overflow: hidden;
    background: var(--msui-bg);
    color: var(--msui-text);
    font: var(--msui-text-sm) / var(--msui-leading-sm) var(--msui-font-sans);
  }
  .stories-grid {
    display: grid;
    grid-template: minmax(0, 1fr) / minmax(0, 1fr) var(--stories-text);
    height: 100%;
  }
  .stories-scene {
    position: relative;
    min-width: 0;
    min-height: 0;
    overflow: hidden;
  }
  .stories-canvas {
    position: absolute;
    inset: 0;
  }
  .stories-text {
    display: flex;
    flex-direction: column;
    min-width: 0;
    min-height: 0;
    background: var(--msui-surface);
    box-shadow: inset 1px 0 var(--msui-line);
  }
  .stories-header {
    display: flex;
    flex: none;
    align-items: center;
    gap: var(--msui-space-2);
    height: 48px;
    padding-inline: var(--msui-space-5) var(--msui-space-3);
    color: var(--msui-text-muted);
    font-size: var(--msui-text-sm);
  }
  .stories-name {
    flex: 1;
    min-width: 0;
    overflow: hidden;
    text-overflow: ellipsis;
    white-space: nowrap;
  }
  .stories-trouble {
    flex: none;
    margin: 0 var(--msui-space-4) var(--msui-space-2);
    overflow-wrap: anywhere;
  }
  .stories-scroll {
    flex: 1 1 0;
    min-height: 0;
  }
  .stories-body {
    max-width: 68ch;
    padding: var(--msui-space-2) var(--msui-space-5) var(--msui-space-5);
    font-size: var(--msui-text-lg);
    line-height: var(--msui-leading-lg);
    overflow-wrap: anywhere;
  }
  /* (the reader's own size: the text as a whole, its pictures and headings with it) */
  .stories-page[data-text='small'] .stories-body {
    zoom: 0.875;
  }
  .stories-page[data-text='large'] .stories-body {
    zoom: 1.25;
  }
  .stories-body h1 {
    margin: 0 0 var(--msui-space-3);
    font-size: var(--msui-text-xl);
    line-height: var(--msui-leading-xl);
    font-weight: var(--msui-weight-title);
  }
  .stories-foot {
    flex: none;
    padding: var(--msui-space-1) var(--msui-space-3);
    box-shadow: inset 0 1px var(--msui-line);
  }
  .stories-foot:not(:has(section)) {
    display: none;
  }
  /* (the text is there first: its foot does not push it as the steps come) */
  .stories-foot[data-coming] {
    display: block;
    min-height: 52px;
  }
  .stories-tools {
    position: absolute;
    top: var(--msui-space-3);
    right: var(--msui-space-3);
    display: flex;
    padding: var(--msui-surface-pad);
    border-radius: var(--msui-radius-lg);
    background: var(--msui-surface-raised);
    box-shadow: var(--msui-float);
    opacity: 0.4;
    transition: opacity var(--msui-motion-fast);
  }
  .stories-tools:is([data-near], :hover, :has(:focus-visible, [aria-expanded='true'])) {
    opacity: 1;
  }
  .stories-tools button {
    --msui-row: 28px;
    color: var(--msui-text-muted);
  }
  .stories-tools button:hover {
    color: var(--msui-text);
  }
  .stories-status {
    position: absolute;
    left: var(--msui-space-3);
    bottom: var(--msui-space-3);
    display: flex;
    align-items: center;
    gap: var(--msui-space-2);
    max-width: calc(100% - 2 * var(--msui-space-3));
    padding: var(--msui-space-1) var(--msui-space-3);
    border-radius: var(--msui-radius-lg);
    background: var(--msui-surface-raised);
    box-shadow: var(--msui-float);
    color: var(--msui-text-muted);
    font-size: var(--msui-text-sm);
  }
  .stories-status:not(:has(button)) {
    pointer-events: none;
  }
  .stories-poster {
    position: absolute;
    inset: 0;
    width: 100%;
    height: 100%;
    object-fit: cover;
    pointer-events: none;
  }
  .stories-apart {
    display: contents;
  }
  .stories-act {
    display: flex;
    gap: var(--msui-space-2);
    padding-top: var(--msui-space-2);
  }
  .stories-wait {
    display: grid;
    gap: var(--msui-space-3);
  }

  /* The scene alone: the text gone, the steps a pill under the picture. */
  .stories-page[data-layout='scene'] .stories-grid {
    grid-template: minmax(0, 1fr) / minmax(0, 1fr);
  }
  .stories-page[data-layout='scene'] .stories-text {
    position: absolute;
    inset: auto 0 var(--msui-space-3);
    width: fit-content;
    max-width: calc(100% - 2 * var(--msui-space-3));
    margin-inline: auto;
    border-radius: var(--msui-radius-lg);
    background: var(--msui-surface-raised);
    box-shadow: var(--msui-float);
  }
  .stories-page[data-layout='scene'] :is(.stories-header, .stories-scroll) {
    display: none;
  }
  .stories-page[data-layout='scene'] .stories-trouble {
    margin: var(--msui-space-2);
  }
  .stories-page[data-layout='scene'] .stories-foot {
    display: flex;
    align-items: center;
    padding: var(--msui-space-1);
    box-shadow: none;
  }
  .stories-page[data-layout='scene'] .stories-status {
    bottom: calc(52px + 2 * var(--msui-space-3));
  }

  /* A part of a page: the page's ground and font, a line around the scene its only edge. */
  .stories-page[data-inline] {
    container-name: inline;
    background: transparent;
  }
  /* (here, where the theme is: a variable set above it would be the page's) */
  [data-apart] > .stories-page[data-inline] {
    background: var(--msui-bg);
  }
  .stories-page[data-inline] .stories-text {
    background: none;
    box-shadow: none;
  }
  .stories-page[data-inline] .stories-foot {
    box-shadow: none;
  }
  .stories-page[data-inline][data-layout='scene'] .stories-text {
    background: var(--msui-surface-raised);
    box-shadow: var(--msui-float);
  }
  .stories-page[data-inline] .stories-body {
    color: var(--stories-ink, var(--msui-text));
    font-family: var(--stories-font, inherit);
  }
  .stories-page[data-inline] .stories-body :is(button, [role='alert']) {
    font-family: var(--msui-font-sans);
  }

  ${tall('stories (orientation: portrait) or (width < 560px)')}
  @container stories (orientation: portrait) or (width < 560px) {
    ${fingers}
  }
  ${tall('inline (width < 760px)')}
  @media (pointer: coarse) {
    .stories-page[data-inline] {
      ${fingers}
    }
  }
  @container inline (width < 560px) {
    .stories-apart {
      display: none;
    }
  }
  /* No room for both (a page at 400%): the page scrolls, the steps stay at its foot. */
  @container stories ((orientation: portrait) or (width < 560px)) and (height < 400px) {
    .stories-page:not([data-layout='scene']) .stories-grid {
      grid-template: 60cqh auto / minmax(0, 1fr);
      overflow-y: auto;
    }
    .stories-page:not([data-layout='scene']) .stories-text {
      display: block;
    }
    .stories-page:not([data-layout='scene']) .stories-foot {
      position: sticky;
      bottom: 0;
      background: var(--msui-surface);
    }
  }
}`,
);
