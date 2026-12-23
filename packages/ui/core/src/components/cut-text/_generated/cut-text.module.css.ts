/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from cut-text.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'cut': 'msui-cut-text-cut',
  'line': 'msui-cut-text-line',
  'whole': 'msui-cut-text-whole',
  'word': 'msui-cut-text-word',
} as const;

defineStyles('components/cut-text/cut-text.module.css', `@layer msui.components {
.msui-cut-text-cut {
  position: relative;
  overflow: hidden;
}

:where(.msui-cut-text-cut) {
  white-space: nowrap;
  text-overflow: ellipsis;
  min-width: 0;
  display: block;
}

.msui-cut-text-cut[hidden] {
  display: none;
}

@keyframes msui-cut {
  from, to {
    --msui-cut: block;
    --msui-cut-shown: visible;
    --msui-cut-ink: 0;
  }
}

.msui-cut-text-cut[data-words] {
  text-overflow: clip;
  hyphenate-character: "…";

  &:before {
    content: attr(data-words) / "";
    display: var(--msui-cut, none);
    padding: inherit;
    text-decoration: inherit;
    white-space: normal;
    word-break: keep-all;
    hyphens: manual;
    position: absolute;
    inset: 0;
    overflow: clip;
  }

  & > .msui-cut-text-whole {
    opacity: var(--msui-cut-ink, 1);
  }

  @supports (animation-timeline: scroll()) {
    animation-name: msui-cut;
    animation-fill-mode: both;
    animation-timeline: scroll(self inline);
  }

  @supports not (animation-timeline: scroll()) {
    --msui-cut: block;
    --msui-cut-shown: visible;
    --msui-cut-ink: 0;
  }
}

.msui-cut-text-cut[data-trails] {
  flex: 1 1 min-content;

  &:before {
    height: 1lh;
    visibility: var(--msui-cut-shown, hidden);
    display: block;
    position: static;
  }

  & > .msui-cut-text-whole {
    position: absolute;
    inset-block-start: 0;
    inset-inline-start: 0;
  }
}

.msui-cut-text-line {
  align-content: flex-start;
  align-items: baseline;
  gap: 1lh var(--msui-space-1);
  white-space: nowrap;
  flex-wrap: wrap;
  min-width: 0;
  height: 1lh;
  display: flex;
  overflow: hidden;
}

:where(.msui-cut-text-line) > * {
  flex: none;
}

:where(.msui-cut-text-line) > .msui-cut-text-cut:where(:not([data-trails])) {
  flex: 0 auto;
}

.msui-cut-text-word {
  max-width: 100%;
  text-decoration: inherit;
  display: inline-block;
}

.msui-cut-text-cut[data-cut] {
  text-overflow: clip;

  &:before {
    content: attr(data-cut) / "";
    position: absolute;
    inset-inline-start: 0;
  }

  & > .msui-cut-text-whole {
    opacity: 0;
  }
}
}
`);
