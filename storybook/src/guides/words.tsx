/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the guides' slides say in more than words: links, sizes, what a command printed.

import type { Child } from '@molstar/ui/dom';

export const mb = (bytes: number) => `${(bytes / 1e6).toFixed(1)} MB`;
export const kb = (bytes: number) => `${Math.round(bytes / 1e3)} kB`;

export const Link = (props: { to: string; children: string }): Child => (
  <a href={props.to} target="_blank" rel="noreferrer">
    {props.children}
  </a>
);

/** To another guide, by its title. */
export const GuideLink = (props: { children: string }): Child => {
  const id = props.children
    .toLowerCase()
    .replace(/[^a-z0-9]+/g, '-')
    .replace(/^-|-$/g, '');
  return (
    <a href={`./?path=/story/guides-${id}--guide`} target="_top">
      {props.children}
    </a>
  );
};

/** What the command printed. */
export const Output = (props: { command: string; children: string }): Child => (
  <pre class="gt-output" tabIndex={0}>
    <b>{props.command}</b>
    {`\n${props.children.trimEnd()}`}
  </pre>
);
