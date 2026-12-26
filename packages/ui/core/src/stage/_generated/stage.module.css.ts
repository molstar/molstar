/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from stage.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../styles/registry.js';

export const classes = {
  'band': 'msui-stage-band',
  'bottom': 'msui-stage-bottom',
  'canvas': 'msui-stage-canvas',
  'chips': 'msui-stage-chips',
  'corner': 'msui-stage-corner',
  'hint': 'msui-stage-hint',
  'hintKey': 'msui-stage-hintKey',
  'hintModes': 'msui-stage-hintModes',
  'hintStatus': 'msui-stage-hintStatus',
  'hintText': 'msui-stage-hintText',
  'hintTitle': 'msui-stage-hintTitle',
  'ink': 'msui-stage-ink',
  'lead': 'msui-stage-lead',
  'line': 'msui-stage-line',
  'marks': 'msui-stage-marks',
  'overlays': 'msui-stage-overlays',
  'row': 'msui-stage-row',
  'slot': 'msui-stage-slot',
  'stage': 'msui-stage-stage',
  'status': 'msui-stage-status',
  'toolDrawing': 'msui-stage-toolDrawing',
  'toolbar': 'msui-stage-toolbar',
  'tools': 'msui-stage-tools',
  'top': 'msui-stage-top',
  'topRight': 'msui-stage-topRight',
  'topRightParts': 'msui-stage-topRightParts',
  'upper': 'msui-stage-upper',
} as const;

defineStyles('stage/stage.module.css', `@layer msui.components {
.msui-stage-stage {
  --msui-stage-edge: var(--msui-space-2);
  --msui-stage-band-fade: var(--msui-space-5);
  --msui-stage-line: calc(9 * var(--msui-unit));
  --msui-stage-bottom-line: calc(var(--msui-header) + 2 * var(--msui-surface-pad));
  --msui-stage-toolbar-room: 0px;
  --msui-stage-top-inset: 0px;
  --msui-stage-inset-top: 0px;
  --msui-stage-inset-right: 0px;
  --msui-stage-inset-bottom: 0px;
  --msui-stage-inset-left: 0px;
  --msui-stage-cover-left: 0px;
  --msui-stage-cover-right: 0px;
  --msui-stage-cover-top-right: 0px;
  --msui-stage-bottom-height: 0px;
  --msui-stage-drawn-left: 0px;
  --msui-stage-middle: max(var(--msui-stage-reserve, 0px), var(--msui-stage-chips-least, 0px));
  --msui-stage-above: calc(var(--msui-stage-inset-top) + var(--msui-stage-toolbar-room) + var(--msui-stage-top-inset));
  background: var(--msui-stage-color, #fff);
  isolation: isolate;
  flex: auto;
  width: 100%;
  min-width: 0;
  height: 100%;
  min-height: 0;
  position: relative;
  overflow: hidden;
}

.msui-stage-canvas {
  opacity: 1;
  transition: opacity var(--msui-motion-slow) var(--msui-ease);
  position: absolute;
  inset: 0;

  &[data-quiet] {
    opacity: 0;
  }

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: -2px;
  }

  &[data-tool-cursor] * {
    cursor: inherit !important;
  }

  @media (prefers-reduced-motion: reduce) {
    transition: none;
  }
}

.msui-stage-marks {
  inset: var(--msui-stage-inset-top) var(--msui-stage-inset-right) var(--msui-stage-inset-bottom)
    var(--msui-stage-inset-left);
  pointer-events: none;
  position: absolute;

  && * {
    pointer-events: none;
  }

  && [data-msui-hit], && [data-msui-hit] * {
    pointer-events: auto;
  }
}

.msui-stage-toolDrawing {
  pointer-events: none;
  width: 100%;
  height: 100%;
  position: absolute;
  inset: 0;
  overflow: hidden;
}

.msui-stage-ink {
  --msui-scale-bar-edge: var(--msui-stage-color, transparent);
  --msui-status-surface: var(--msui-surface-raised);
  --msui-status-float: var(--msui-float);
  --msui-status-pad: var(--msui-surface-pad);
  --msui-status-halo: transparent;
  color: var(--msui-text);
  font-size: var(--msui-text-sm);
  line-height: var(--msui-leading-sm);
  pointer-events: none;
  position: absolute;
  inset: 0;
}

.msui-stage-slot {
  pointer-events: none;
}

:where(.msui-stage-slot) > * {
  pointer-events: auto;
}

:where(.msui-stage-line) {
  overflow-clip-margin: 12px;
  white-space: nowrap;
  flex-wrap: nowrap;
  min-width: 0;
  display: flex;
  overflow: clip;
}

:where(.msui-stage-line) > * {
  overflow-clip-margin: 8px;
  text-overflow: ellipsis;
  flex: 0 auto;
  min-width: 0;
  overflow: clip;
}

:where(.msui-stage-line) > :where(:not(:last-child)) {
  flex-shrink: 1000;
}

.msui-stage-toolbar {
  top: calc(var(--msui-stage-inset-top) + var(--msui-stage-edge));
  right: calc(var(--msui-stage-edge) + var(--msui-stage-inset-right) + var(--msui-stage-cover-top-right));
  left: calc(var(--msui-stage-edge) + var(--msui-stage-inset-left));
  height: var(--msui-stage-line);
  align-items: stretch;
  position: absolute;
}

.msui-stage-stage:has( > .msui-stage-ink > .msui-stage-toolbar > *) {
  --msui-stage-toolbar-room: calc(var(--msui-stage-line) + var(--msui-stage-edge));
}

.msui-stage-top {
  top: calc(var(--msui-stage-inset-top) + var(--msui-stage-toolbar-room));
  right: var(--msui-stage-inset-right);
  left: var(--msui-stage-inset-left);
  pointer-events: none;
  position: absolute;

  &:after {
    content: "";
    height: var(--msui-stage-band-fade);
    background: linear-gradient(to bottom, var(--msui-stage-color, #fff), transparent);
    display: block;
  }

  &[hidden] {
    display: none;
  }
}

.msui-stage-band {
  background: var(--msui-stage-color, #fff);
  pointer-events: auto;
  overflow-x: clip;
}

.msui-stage-upper {
  top: calc(var(--msui-stage-above) + var(--msui-stage-edge));
  right: calc(var(--msui-stage-edge) + var(--msui-stage-inset-right) + var(--msui-stage-cover-top-right));
  bottom: calc(var(--msui-stage-edge) +
    var(--msui-stage-inset-bottom) +
    var(--msui-stage-bottom-height) +
    var(--msui-stage-edge));
  left: calc(var(--msui-stage-edge) + var(--msui-stage-inset-left));
  align-items: flex-start;
  gap: var(--msui-space-2);
  pointer-events: none;
  display: flex;
  position: absolute;
  container-type: inline-size;
}

.msui-stage-lead {
  justify-items: start;
  gap: var(--msui-space-2);
  flex: 0 auto;
  grid-template-columns: minmax(0, auto);
  align-content: start;
  align-self: stretch;
  min-width: 0;
  display: grid;
}

:where(.msui-stage-lead) > * {
  overflow-clip-margin: 8px;
  text-overflow: ellipsis;
  white-space: nowrap;
  min-width: 0;
  max-width: 100%;
  overflow: clip;
}

.msui-stage-bottom {
  --msui-stage-drawn-past: max(0px,
    var(--msui-stage-drawn-left) -
    var(--msui-stage-edge) -
    var(--msui-stage-inset-left) -
    var(--msui-stage-cover-left));
  right: calc(var(--msui-stage-edge) + var(--msui-stage-inset-right) + var(--msui-stage-cover-right));
  bottom: calc(var(--msui-stage-edge) + var(--msui-stage-inset-bottom));
  left: calc(var(--msui-stage-edge) + var(--msui-stage-inset-left) + var(--msui-stage-cover-left));
  grid-template-columns: minmax(max-content, 1fr) minmax(var(--msui-stage-middle), auto) minmax(max-content, 1fr);
  align-items: end;
  gap: var(--msui-space-2);
  pointer-events: none;
  grid-template-areas: "status chips corner";
  display: grid;
  position: absolute;
  container-type: inline-size;
}

.msui-stage-status {
  --msui-stage-status-most: calc(100cqi -
    var(--msui-stage-corner-width, 0px) -
    var(--msui-stage-middle) -
    2 *
    var(--msui-space-2));
  max-width: calc(var(--msui-stage-status-most) - var(--msui-stage-drawn-past));
  margin-left: var(--msui-stage-drawn-past);
  align-items: end;
  gap: var(--msui-space-1);
  grid-area: status;
  min-width: 0;
  padding-block-end: max(0px, calc((var(--msui-stage-bottom-line) - var(--msui-row) - 2 * var(--msui-status-pad)) / 2));
}

.msui-stage-stage[data-reserve] .msui-stage-status {
  max-width: calc(min(var(--msui-stage-status-most), 50cqi - var(--msui-stage-reserve, 0px) / 2 - var(--msui-space-2)) -
    var(--msui-stage-drawn-past));
}

.msui-stage-chips {
  justify-content: center;
  gap: var(--msui-space-1);
  grid-area: chips;
}

.msui-stage-chips:not(:empty, :has([data-msui-chips])) {
  height: var(--msui-stage-bottom-line);
  align-items: center;
}

.msui-stage-corner {
  --msui-hover-label-right: 0px;
  --msui-hover-label-bottom: calc(100% + var(--msui-space-2));
  grid-area: corner;
  justify-content: flex-end;
  align-items: end;
  min-width: 0;
  display: flex;
}

.msui-stage-row {
  --msui-selection-bar-height: var(--msui-stage-bottom-line);
  min-height: var(--msui-stage-bottom-line);
  justify-content: flex-end;
  align-items: center;
  gap: var(--msui-space-2);
  margin-right: var(--msui-space-2);
  pointer-events: none;
  flex: 0 auto;
  min-width: 0;

  & > * {
    pointer-events: auto;
  }

  &:empty {
    min-height: 0;
    margin-right: 0;
  }
}

.msui-stage-tools {
  transition: opacity var(--msui-motion-fast) var(--msui-ease);
  flex: none;
  display: flex;

  .msui-stage-stage[data-toolbar="hidden"] & {
    opacity: 0;
    pointer-events: none;
  }

  .msui-stage-stage[data-toolbar="hidden"] &:focus-within {
    opacity: 1;
    pointer-events: auto;
  }
}

.msui-stage-bottom:has( > .msui-stage-corner > .msui-stage-row > *) {
  grid-template-columns: minmax(0, 1fr) auto;
  grid-template-areas: "status status"
                       "chips corner";

  & > .msui-stage-status {
    max-width: none;
  }
}

.msui-stage-stage:is([data-compact], [data-stacked]) {
  & .msui-stage-bottom {
    grid-template-columns: minmax(0, 1fr) auto;
    grid-template-areas: "status status"
                         "chips corner";
  }

  & .msui-stage-status {
    max-width: none;
  }

  & .msui-stage-chips {
    justify-content: flex-start;
  }
}

.msui-stage-stage[data-reserve]:is([data-compact], [data-stacked]) .msui-stage-chips:not(:has([data-msui-chips])), .msui-stage-stage[data-reserve] .msui-stage-bottom:has( > .msui-stage-corner > .msui-stage-row > *) > .msui-stage-chips:not(:has([data-msui-chips])) {
  box-sizing: border-box;
  padding-left: max(var(--msui-stage-drawn-past),
    min(50cqi - var(--msui-stage-reserve, 0px) / 2, 100% - var(--msui-stage-reserve, 0px)));
  justify-content: flex-start;
}

:where(.msui-stage-toolbar, .msui-stage-lead, .msui-stage-status, .msui-stage-chips, .msui-stage-row) > *, .msui-stage-tools {
  transition: opacity var(--msui-motion-fast) var(--msui-ease);
}

.msui-stage-stage[data-idle] {
  & :is(.msui-stage-toolbar, .msui-stage-lead, .msui-stage-status, .msui-stage-chips, .msui-stage-row) > :not([data-msui-stage-stays]), & .msui-stage-tools {
    opacity: 0;
    transition: opacity var(--msui-exit);

    &, & * {
      pointer-events: none;
    }
  }
}

.msui-stage-overlays {
  inset: var(--msui-stage-inset-top) var(--msui-stage-inset-right) var(--msui-stage-inset-bottom)
    var(--msui-stage-inset-left);
  position: absolute;
}

.msui-stage-topRight {
  pointer-events: none;
  max-width: min(calc(70 * var(--msui-unit)), 60%);
  max-height: 100%;
  margin: calc(-1 * var(--msui-space-2)) calc(-1 * var(--msui-space-2)) calc(-1 * var(--msui-space-2)) auto;
  flex: none;
}

.msui-stage-topRightParts {
  align-items: flex-end;
  gap: var(--msui-space-2);
  padding: var(--msui-space-2);
  flex-direction: column;
  display: flex;
}

.msui-stage-hint {
  top: calc(var(--msui-stage-toolbar-room, 0px) + var(--msui-stage-top-inset, 0px) + var(--msui-space-3));
  z-index: var(--msui-z-raised, 1);
  align-items: center;
  gap: var(--msui-space-1) var(--msui-space-2);
  max-width: calc(100% - 2 * var(--msui-space-3));
  box-sizing: border-box;
  --msui-stage-chip-button: calc(7 * var(--msui-unit));
  --msui-segmented-bare-height: var(--msui-stage-chip-button);
  padding: var(--msui-surface-pad);
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface-raised);
  box-shadow: var(--msui-float);
  color: var(--msui-text);
  font-size: var(--msui-text-sm);
  line-height: var(--msui-leading-sm);
  flex-wrap: wrap;
  width: max-content;
  display: flex;
  position: absolute;
  left: 50%;
  transform: translateX(-50%);

  && > button {
    --msui-button-height: var(--msui-stage-chip-button);
  }
}

.msui-stage-hintModes {
  flex: none;
}

.msui-stage-hint[data-placement="line"] {
  z-index: auto;
  white-space: nowrap;
  flex-wrap: nowrap;
  max-width: none;
  height: 100%;
  position: relative;
  top: auto;
  left: auto;
  transform: none;

  & .msui-stage-hintText {
    white-space: nowrap;
    flex: none;
  }
}

.msui-stage-hintText {
  flex: 1 1 calc(40 * var(--msui-unit));
  white-space: normal;
  overflow-wrap: anywhere;
  margin-inline-start: calc(var(--msui-space-3) - var(--msui-surface-pad));
}

.msui-stage-hintTitle {
  font-weight: var(--msui-weight-strong);
}

.msui-stage-hintStatus {
  color: var(--msui-text-muted);
}

.msui-stage-hintKey {
  padding: 0 var(--msui-space-1);
  border-radius: var(--msui-radius-sm);
  box-shadow: inset 0 0 0 1px var(--msui-line);
  color: var(--msui-text-muted);
  font-family: inherit;
  font-size: var(--msui-text-xs);
  line-height: var(--msui-leading-sm);
  flex: none;
}
}
`);
