/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from bar.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'barClip': 'msui-playback-bar-barClip',
  'barFold': 'msui-playback-bar-barFold',
  'barGroup': 'msui-playback-bar-barGroup',
  'barMark': 'msui-playback-bar-barMark',
  'barOpens': 'msui-playback-bar-barOpens',
  'barPosition': 'msui-playback-bar-barPosition',
  'barSr': 'msui-playback-bar-barSr',
  'barTime': 'msui-playback-bar-barTime',
  'playbackBar': 'msui-playback-bar-playbackBar',
} as const;

defineStyles('components/playback/bar.module.css', `@layer msui.components {
.msui-playback-bar-playbackBar {
  --msui-icon-size: var(--msui-icon);
  align-items: center;
  gap: var(--msui-space-2);
  box-sizing: border-box;
  min-width: 0;
  max-width: 100%;
  width: var(--msui-playback-width, 448px);
  padding: var(--msui-surface-pad);
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface-raised);
  box-shadow: var(--msui-float);
  color: var(--msui-text);
  font: var(--msui-text-sm) / var(--msui-leading-sm) var(--msui-font-sans);
  animation: msui-playback-enter var(--msui-enter) both;
  display: flex;
  container: msui-playback / inline-size;

  &[data-layout="compact"] {
    width: var(--msui-playback-compact-width, 320px);
    gap: var(--msui-space-1);
  }

  &[data-size="lg"] {
    --msui-row: 44px;
    --msui-icon: 20px;
    --msui-text-xs: var(--msui-text-sm);
  }

  &:not(:has([data-grow])) {
    width: fit-content;
    container-type: normal;
  }

  &[data-variant="inline"] {
    width: 100%;
    box-shadow: none;
    background: none;
    border-radius: 0;
    padding: 0;
    animation: none;
  }

  & button {
    color: var(--msui-text-muted);

    &:hover:not(:disabled, [aria-disabled="true"]), &[aria-pressed="true"], &[aria-expanded="true"] {
      color: var(--msui-text);
    }

    &[aria-disabled="true"] {
      color: var(--msui-text-subtle);
      opacity: .4;
    }
  }
}

@keyframes msui-playback-enter {
  from {
    opacity: 0;
    translate: 0 var(--msui-rise);
  }
}

.msui-playback-bar-barGroup {
  flex: none;
  align-items: center;
  min-width: 0;
  display: flex;

  & + & {
    border-inline-start: 1px solid var(--msui-line);
    padding-inline-start: var(--msui-space-2);
  }

  &[data-grow] {
    flex: 1 1 0;
  }

  & input.msui-playback-scrubber-range {
    min-width: var(--msui-playback-scrubber-min, 64px);
  }
}

.msui-playback-bar-barClip {
  flex: 1 1 0;
  align-items: center;
  min-width: 0;
  display: flex;
}

.msui-playback-bar-barFold {
  flex: none;
  display: inline-flex;
  position: relative;

  &[data-playing]:after {
    inset-inline: 4px;
    background: linear-gradient(to right,
      var(--msui-text-muted) var(--msui-progress, 0%),
      var(--msui-line) var(--msui-progress, 0%));
    content: "";
    pointer-events: none;
    border-radius: 1px;
    height: 2px;
    position: absolute;
    bottom: 1px;
  }
}

.msui-playback-bar-barPosition:where(:not(.msui-button-button)), .msui-playback-bar-barPosition.msui-button-button:where(:not(:disabled, [aria-disabled])), .msui-playback-bar-barTime {
  min-width: 40px;
  padding-inline: var(--msui-space-1);
  color: var(--msui-text-muted);
  font-size: var(--msui-text-xs);
  font-variant-numeric: tabular-nums;
  text-align: center;
  white-space: nowrap;
  flex: none;
}

.msui-playback-bar-barTime {
  min-width: 72px;
}

.msui-playback-bar-barSr {
  clip-path: inset(50%);
  white-space: nowrap;
  width: 1px;
  height: 1px;
  position: absolute;
  overflow: hidden;
}

.msui-playback-bar-barPosition.msui-button-button.msui-button-button:where(:not(:hover, :active, [aria-expanded="true"], [aria-pressed], [aria-busy])) {
  box-shadow: none;
  background: none;
}

.msui-playback-bar-barOpens {
  --msui-icon-size: var(--msui-icon-sm);
  display: inline-flex;
}

.msui-playback-bar-barPosition:focus-visible {
  outline: 2px solid var(--msui-focus);
  outline-offset: -2px;
  border-radius: var(--msui-radius-sm);
}

.msui-playback-bar-barMark {
  width: var(--msui-row);
  height: var(--msui-row);
  color: var(--msui-text-muted);
  flex: none;
  justify-content: center;
  align-items: center;
  display: inline-flex;
}

@container msui-playback (width < 360px) {
  .msui-playback-bar-barTime {
    display: none;
  }
}

@container msui-playback (width < 460px) {
  .msui-playback-bar-playbackBar[data-size="lg"] .msui-playback-bar-barTime {
    display: none;
  }
}

@container msui-playback (width < 280px) {
  .msui-playback-bar-barPosition:where(:not(.msui-button-button)), .msui-playback-bar-barPosition.msui-button-button, .msui-playback-bar-barMark {
    display: none;
  }
}

@container msui-playback (width < 368px) {
  .msui-playback-bar-playbackBar[data-size="lg"] :is(.msui-playback-bar-barPosition.msui-button-button, .msui-playback-bar-barPosition, .msui-playback-bar-barMark) {
    display: none;
  }
}
}
`);
