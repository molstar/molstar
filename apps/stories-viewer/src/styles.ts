/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The styles of the page that says what this is, over the tokens of `@molstar/ui`; a story's are `@molstar/mvs-stories`'.

import { defineStyles } from '@molstar/ui/styles/registry';

defineStyles(
  'stories-viewer/about',
  `@layer msui.components {
  .about {
    height: 100%;
    overflow: auto;
    background: var(--msui-bg);
    color: var(--msui-text);
    font: var(--msui-text-lg) / var(--msui-leading-lg) var(--msui-font-sans);
  }
  .about-sheet {
    display: grid;
    gap: var(--msui-space-5);
    max-width: 1040px;
    margin-inline: auto;
    padding: clamp(24px, 7vh, 72px) clamp(16px, 4vw, 40px) 48px;
  }
  .about h1,
  .about h2,
  .about p {
    margin: 0;
  }
  .about h1 {
    max-width: 20ch;
    font-size: clamp(30px, 5vw, 44px);
    line-height: 1.12;
    letter-spacing: -0.02em;
    font-weight: var(--msui-weight-title);
    text-wrap: balance;
  }
  .about h2 {
    margin-top: var(--msui-space-4);
    font-size: var(--msui-text-xl);
    line-height: var(--msui-leading-xl);
    font-weight: var(--msui-weight-title);
  }
  .about-lead {
    max-width: 58ch;
    color: var(--msui-text-muted);
    text-wrap: pretty;
  }
  .about-stories {
    display: grid;
    grid-template-columns: repeat(auto-fill, minmax(min(100%, 270px), 1fr));
    gap: var(--msui-space-4);
    margin: 0;
    padding: 0;
    list-style: none;
  }
  .about-story {
    display: grid;
    grid-template-rows: auto 1fr;
    height: 100%;
    overflow: hidden;
    border-radius: var(--msui-radius-lg);
    background: var(--msui-surface);
    box-shadow: var(--msui-float);
    color: inherit;
    text-decoration: none;
  }
  .about-story:hover .about-title {
    text-decoration: underline;
    text-underline-offset: 3px;
  }
  .about-story:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: 2px;
  }
  .about-story img {
    display: block;
    width: 100%;
    height: auto;
    aspect-ratio: 8 / 5;
    object-fit: cover;
    background: #fff;
  }
  .about-words {
    display: grid;
    align-content: start;
    gap: var(--msui-space-1);
    padding: var(--msui-space-3) var(--msui-space-4) var(--msui-space-4);
  }
  .about-title {
    font-weight: var(--msui-weight-title);
  }
  .about-line {
    color: var(--msui-text-muted);
    font-size: var(--msui-text-md);
    line-height: var(--msui-leading-md);
  }
  .about-own {
    display: grid;
    gap: var(--msui-space-3);
    max-width: 68ch;
  }
  .about code {
    padding: 2px 6px;
    border-radius: var(--msui-radius-sm);
    background: var(--msui-surface);
    box-shadow: inset 0 0 0 1px var(--msui-line);
    font: 0.875em var(--msui-font-mono);
    overflow-wrap: anywhere;
  }
  .about p a {
    color: var(--msui-accent-strong);
    text-underline-offset: 3px;
  }
}`,
);
