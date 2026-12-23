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
    --msui-cut-ink: transparent;
    --msui-cut-shadow: none;
    --msui-cut-forced: 0;
    --msui-cut-box: inline-block;
    text-overflow: clip;
  }
}

.msui-cut-text-cut[data-words] {
  hyphenate-character: "…";

  &:after {
    content: attr(data-words);
    content: attr(data-words) / "";
    display: var(--msui-cut, none);
    padding: inherit;
    text-decoration: inherit;
    text-align: start;
    white-space: normal;
    word-break: normal;
    hyphens: manual;
    position: absolute;
    inset: 0;
    overflow: clip;
  }

  & > .msui-cut-text-whole {
    color: var(--msui-cut-ink, inherit);
    text-shadow: var(--msui-cut-shadow, inherit);
    display: var(--msui-cut-box, inline);

    @media (forced-colors: active) {
      opacity: var(--msui-cut-forced, 1);
    }
  }

  @supports (animation-timeline: scroll()) and (hyphenate-character: "…") and (content: "…" / "") {
    animation-name: msui-cut;
    animation-fill-mode: both;
    animation-timeline: scroll(self inline);
  }

  @supports (not (animation-timeline: scroll())) and (hyphenate-character: "…") and (content: "…" / "") {
    --msui-cut: block;
    --msui-cut-shown: visible;
    --msui-cut-ink: transparent;
    --msui-cut-shadow: none;
    --msui-cut-forced: 0;
    text-overflow: clip;

    &:after {
      vertical-align: top;
      max-width: 100%;
      height: 1lh;
      padding: 0;
      display: inline-block;
      position: static;
      overflow: visible clip;
    }

    & > .msui-cut-text-whole {
      position: absolute;
      inset-block-start: 0;
      inset-inline-start: 0;
    }
  }
}

.msui-cut-text-cut[data-trails] {
  flex: 1 1 min-content;

  &:after {
    text-align: inherit;
    height: 1lh;
    visibility: var(--msui-cut-shown, hidden);
    padding: 0;
    display: block;
    position: relative;
    inset: auto;
  }

  &:before {
    content: attr(data-words);
    visibility: hidden;
    position: absolute;
    inset-block-start: 0;
    inset-inline-start: 0;
  }

  & > .msui-cut-text-whole {
    text-overflow: ellipsis;
    position: absolute;
    inset-block-start: 0;
    inset-inline: 0;
    overflow: hidden;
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
    content: attr(data-cut);
    content: attr(data-cut) / "";
    position: absolute;
    inset-inline-start: 0;
  }

  & > .msui-cut-text-whole {
    color: #0000;
    text-shadow: none;

    @media (forced-colors: active) {
      opacity: 0;
    }
  }
}
}
`);
