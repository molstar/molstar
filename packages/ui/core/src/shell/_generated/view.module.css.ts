/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from view.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../styles/registry.js';

export const classes = {
  'actions': 'msui-shell-view-actions',
  'body': 'msui-shell-view-body',
  'bodyContent': 'msui-shell-view-bodyContent',
  'bodyHost': 'msui-shell-view-bodyHost',
  'bodyWrap': 'msui-shell-view-bodyWrap',
  'fill': 'msui-shell-view-fill',
  'fillHost': 'msui-shell-view-fillHost',
  'footerSlot': 'msui-shell-view-footerSlot',
  'frame': 'msui-shell-view-frame',
  'header': 'msui-shell-view-header',
  'headerButton': 'msui-shell-view-headerButton',
  'host': 'msui-shell-view-host',
  'kind': 'msui-shell-view-kind',
  'loadFailed': 'msui-shell-view-loadFailed',
  'title': 'msui-shell-view-title',
  'words': 'msui-shell-view-words',
} as const;

defineStyles('shell/view.module.css', `@layer msui.components {
.msui-shell-view-frame {
  --msui-view-pad: 6px;
  --msui-scroll-edge: var(--msui-view-pad);
  width: 100%;
  min-width: 0;
  height: 100%;
  min-height: 0;
  color: var(--msui-text);
  font: var(--msui-text-sm) / var(--msui-leading-sm) var(--msui-font-sans);
  flex-direction: column;
  flex: auto;
  display: flex;
}

.msui-shell-view-header {
  &[data-head="rail"] {
    box-sizing: border-box;
    height: var(--msui-shell-head, var(--msui-header));
    padding-top: var(--msui-shell-head-inset, 0px);
  }
}

.msui-shell-view-words {
  flex: auto;

  & > .msui-shell-view-title {
    flex: auto;
  }
}

.msui-shell-view-title[data-view] {
  align-items: center;
  display: flex;
}

.msui-shell-view-kind {
  padding-inline: var(--msui-space-1);
  color: var(--msui-text-muted);
  font-size: var(--msui-text-sm);
  line-height: var(--msui-leading-sm);
  white-space: nowrap;
  flex: none;
}

.msui-shell-view-actions {
  align-items: center;
  gap: var(--msui-space-1);
  flex: none;
  display: flex;
}

.msui-shell-view-header .msui-shell-view-actions button.msui-button-button {
  --msui-button-height: var(--msui-row);
  --msui-button-icon: var(--msui-icon-sm);

  &[data-icon-only] {
    margin-inline: calc(-.5 * var(--msui-unit));
  }
}

.msui-shell-view-headerButton {
  margin-inline: calc(-.5 * var(--msui-unit));
  flex: none;
  display: inline-flex;
}

.msui-shell-view-header button.msui-shell-view-headerButton, .msui-shell-view-header .msui-shell-view-headerButton > button {
  --msui-button-icon: var(--msui-icon-sm);
}

.msui-shell-view-bodyWrap {
  flex-direction: column;
  flex: auto;
  min-width: 0;
  min-height: 0;
  display: flex;
}

.msui-shell-view-body {
  flex: auto;
  min-height: 0;
}

.msui-shell-view-footerSlot {
  padding: var(--msui-space-1) var(--msui-view-pad);
  box-shadow: 0 -1px 0 var(--msui-shell-line, var(--msui-line));
  flex: none;

  &:empty {
    display: none;
  }
}

.msui-shell-view-bodyContent {
  min-height: 100%;
  padding: var(--msui-space-1) var(--msui-view-pad) var(--msui-view-pad);
  flex-direction: column;
  display: flex;
}

[data-band][data-bare] .msui-shell-view-bodyContent {
  padding: 0;
}

.msui-shell-view-frame:has( > .msui-shell-view-header [role="tablist"]) .msui-shell-view-bodyContent {
  padding-top: var(--msui-space-2);
}

.msui-shell-view-bodyHost {
  gap: var(--msui-space-2);
  flex-direction: column;
  flex: 1 0 auto;
  min-width: 0;
  display: flex;
}

[data-band][data-edge="top"] [data-band-body] > .msui-shell-view-frame, [data-band][data-edge="bottom"] [data-band-body] > .msui-shell-view-frame {
  height: max-content;
}

[data-band][data-edge="left"] [data-band-body] > .msui-shell-view-frame, [data-band][data-edge="right"] [data-band-body] > .msui-shell-view-frame {
  width: max-content;
  height: 100%;
}

[data-band][data-edge="left"] [data-band-body] > .msui-shell-view-frame[data-placement="band"] > * > .msui-shell-view-bodyWrap > .msui-shell-view-body > * > .msui-shell-view-bodyContent, [data-band][data-edge="right"] [data-band-body] > .msui-shell-view-frame[data-placement="band"] > * > .msui-shell-view-bodyWrap > .msui-shell-view-body > * > .msui-shell-view-bodyContent {
  height: 100%;
  min-height: max-content;
}

.msui-shell-view-fill {
  min-height: 0;
  padding: var(--msui-space-1) var(--msui-view-pad) var(--msui-view-pad);
  flex-direction: column;
  flex: auto;
  display: flex;

  &:has(.msui-shell-view-frame) {
    padding: 0;
  }
}

.msui-shell-view-fillHost {
  gap: var(--msui-space-2);
  flex-direction: column;
  flex: auto;
  min-height: 0;
  display: flex;
}

.msui-shell-view-host {
  min-width: 0;
}

.msui-shell-view-loadFailed {
  align-items: center;
  gap: var(--msui-space-2);
  min-width: 0;
  color: var(--msui-text-muted);
  display: flex;
}

.msui-shell-view-bodyContent [data-view-toolbar]:first-child:has( > input) {
  z-index: 1;
  background: var(--msui-surface);
  position: sticky;
  top: 0;
}

.msui-shell-view-body:has(.msui-shell-view-bodyContent [data-view-toolbar]:first-child > input:first-child) > * {
  animation-name: msui-fade-scroll-bottom;
  animation-range: calc(100% - 24px) 100%;
}
}
`);
