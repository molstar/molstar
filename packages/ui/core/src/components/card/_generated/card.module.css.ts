/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from card.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'body': 'msui-card-body',
  'card': 'msui-card-card',
  'content': 'msui-card-content',
  'footer': 'msui-card-footer',
  'header': 'msui-card-header',
  'room': 'msui-card-room',
  'surface': 'msui-card-surface',
  'title': 'msui-card-title',
} as const;

defineStyles('components/card/card.module.css', `@layer msui.components {
.msui-card-surface {
  box-sizing: border-box;
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface);
  min-width: 0;
  min-height: 0;
  box-shadow: var(--msui-edge), var(--msui-shadow-float);
  pointer-events: auto;
}

.msui-card-header {
  align-items: center;
  gap: var(--msui-space-1);
  height: var(--msui-header);
  padding-inline: calc(var(--msui-view-pad, 6px) + var(--msui-inner));
  flex: none;
  min-width: 0;
  display: flex;
}

.msui-card-title {
  white-space: nowrap;
  min-width: 0;
  font-size: var(--msui-text-sm);
  font-weight: var(--msui-weight-title);
  line-height: var(--msui-leading-sm);
  mask-image: linear-gradient(to right, #000 calc(100% - var(--msui-fade)), transparent);
  flex: 1;
  margin: 0;
  animation-name: msui-fade-overflow;
  animation-fill-mode: both;
  animation-timeline: scroll(self inline);
  overflow: hidden;
}

.msui-card-card {
  --msui-card-w: clamp(calc(55 * var(--msui-unit)), 40cqi, calc(80 * var(--msui-unit)));
  --msui-card-h: auto;
  width: var(--msui-card-w);
  height: var(--msui-card-h);
  min-height: var(--msui-header);
  color: var(--msui-text);
  white-space: normal;
  grid-template-rows: auto minmax(0, 1fr) auto;
  display: grid;

  &[data-folded] {
    height: auto;
  }

  & > .msui-card-header button[aria-expanded="true"]:not(:hover, :active) {
    background: none;
  }
}

.msui-card-body {
  min-height: 0;

  &[hidden] {
    display: none;
  }
}

.msui-card-content {
  padding: 0 calc(var(--msui-view-pad, 6px) + var(--msui-inner)) var(--msui-space-2);
  color: var(--msui-text-muted);
  overflow-wrap: anywhere;
}

.msui-card-footer {
  align-items: center;
  gap: var(--msui-space-1);
  min-width: 0;
  height: var(--msui-header);
  padding-inline: var(--msui-view-pad, 6px);
  display: flex;

  &[hidden] {
    display: none;
  }
}

.msui-card-room {
  --msui-over-x: 0px;
  --msui-over-y: 0px;
  --msui-over-w: 100%;
  --msui-over-h: 100%;
  left: var(--msui-over-x);
  top: var(--msui-over-y);
  width: var(--msui-over-w);
  height: var(--msui-over-h);
  z-index: 2;
  box-sizing: border-box;
  padding: var(--msui-stage-edge, var(--msui-space-2));
  pointer-events: none;
  display: flex;
  position: absolute;
  container-type: size;

  & > .msui-card-surface {
    flex: none;
    max-width: 100%;
    max-height: 100%;
  }

  &[data-at="center"] {
    background: color-mix(in srgb,
      var(--msui-stage-color, var(--msui-bg)) calc((1 - var(--msui-stage-over-dim, .6)) * 100%),
      transparent);
    justify-content: center;
    align-items: center;
  }

  &:is([data-at="top-left"], [data-at="top-right"]) {
    align-items: flex-start;
  }

  &:is([data-at="bottom-left"], [data-at="bottom-right"]) {
    align-items: flex-end;
  }

  &:is([data-at="top-right"], [data-at="bottom-right"]) {
    justify-content: flex-end;
  }
}
}
`);
