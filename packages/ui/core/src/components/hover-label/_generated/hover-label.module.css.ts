/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from hover-label.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'body': 'msui-hover-label-body',
  'code': 'msui-hover-label-code',
  'corner': 'msui-hover-label-corner',
  'cursor': 'msui-hover-label-cursor',
  'item': 'msui-hover-label-item',
  'label': 'msui-hover-label-label',
  'link': 'msui-hover-label-link',
  'out': 'msui-hover-label-out',
  'primary': 'msui-hover-label-primary',
  'secondary': 'msui-hover-label-secondary',
  'top': 'msui-hover-label-top',
} as const;

defineStyles('components/hover-label/hover-label.module.css', `@layer msui.components {
.msui-hover-label-label {
  z-index: var(--msui-z-tooltip);
  max-width: calc(70 * var(--msui-unit));
  padding: var(--msui-space-2) var(--msui-space-3);
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface-raised);
  box-shadow: inset 0 0 0 1px var(--msui-line),
    var(--msui-shadow-float);
  color: var(--msui-text);
  font-size: var(--msui-text-sm);
  line-height: var(--msui-leading-sm);
  pointer-events: none;
  transition: none;
  position: absolute;
}

.msui-hover-label-cursor {
  transform: translate(var(--msui-hover-x, 0px), var(--msui-hover-y, 0px));
  will-change: transform;
  top: 0;
  left: 0;
}

.msui-hover-label-corner {
  right: var(--msui-hover-label-right, var(--msui-space-3));
  bottom: var(--msui-hover-label-bottom, var(--msui-space-3));
  width: max-content;
}

.msui-hover-label-top {
  width: max-content;
  max-width: 100%;
  position: relative;
}

.msui-hover-label-top.msui-hover-label-out {
  transition: opacity var(--msui-motion-fast) var(--msui-ease-in),
    visibility 0s var(--msui-motion-fast),
    display var(--msui-motion-fast) allow-discrete;
  display: none;
}

.msui-hover-label-body {
  --cap: var(--msui-hover-label-height, calc(64 * var(--msui-unit)));
  max-height: var(--cap);
  overflow-wrap: anywhere;
  mask-image: linear-gradient(to bottom, #000 calc(var(--cap) - 2.5em), transparent var(--cap));
  display: grid;
  overflow: hidden;
}

.msui-hover-label-out {
  opacity: 0;
  visibility: hidden;
  transition: opacity var(--msui-motion-fast) var(--msui-ease-in),
    visibility 0s var(--msui-motion-fast);

  @media (prefers-reduced-motion: reduce) {
    transition: none;
  }
}

.msui-hover-label-primary {
  font-weight: var(--msui-weight-strong);
}

.msui-hover-label-secondary {
  color: var(--msui-text-muted);
}

.msui-hover-label-item {
  text-indent: -1em;
  padding-inline-start: 1em;
}

.msui-hover-label-link {
  color: var(--msui-accent-strong);
  text-decoration: underline;
}

.msui-hover-label-code {
  font-family: var(--msui-font-mono);
  font-size: .95em;
}
}
`);
