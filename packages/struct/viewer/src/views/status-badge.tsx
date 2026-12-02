/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The status mark beside the app's name (`viewerSpec.badge`, viewer › Composition: "Beta"): one element for every
// place that names the app (Home's heading, Help), drawn only when the spec has a badge.

import type { Child } from '@molstar/ui/dom';

/** `text` as a small outlined mark; nothing when the spec has none. */
export function StatusBadge(props: { text: string | undefined }): Child {
  if (!props.text) return null;
  return (
    <span
      data-struct-badge=""
      style="display: inline-block; flex: none; padding: 0 var(--msui-space-2); border: 1px solid var(--msui-accent); border-radius: var(--msui-radius-sm); color: var(--msui-accent); font-size: var(--msui-text-xs); font-weight: var(--msui-weight-strong); line-height: 1.5; text-transform: uppercase; letter-spacing: 0.04em; vertical-align: middle;"
    >
      {props.text}
    </span>
  );
}
