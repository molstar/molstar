/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The status mark beside the app's name (`viewerSpec.badge`, viewer › Composition: "Beta"): one element for every
// place that names the app (Home's heading, Help), drawn only when the spec has a badge.

import type { Child } from '@molstar/ui/dom';
import { defineStyles } from '@molstar/ui/styles/registry';
import { ViewerRoot } from '../theme.js';

// A small outlined mark in the muted ink: a status, not an action (viewer › Visual language: the accent is for actions).
const R = `[${ViewerRoot}]`;
defineStyles(
  'struct-viewer/status-badge',
  `@layer msui.components {
  ${R} [data-struct-badge] {
    display: inline-block;
    flex: none;
    padding: 0 var(--msui-space-2);
    border: 1px solid var(--msui-surface-edge);
    border-radius: var(--msui-radius-sm);
    color: var(--msui-text-muted);
    font-size: var(--msui-text-xs);
    font-weight: var(--msui-weight-strong);
    line-height: 1.5;
    letter-spacing: 0.04em;
    text-transform: uppercase;
    vertical-align: middle;
  }
}`,
);

/** `text` as a small outlined mark; nothing when the spec has none. */
export function StatusBadge(props: { text: string | undefined }): Child {
  if (!props.text) return null;
  return <span data-struct-badge="">{props.text}</span>;
}
