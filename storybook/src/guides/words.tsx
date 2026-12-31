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

/** The guides that others lead to, and the folder of the sidebar each is in (its story's `title`). */
const Folders: Readonly<Record<string, string>> = {
  'An app of your own around a molecule': 'making-an-app',
  'From the viewer to an app': 'making-an-app',
  'A presentation with live molecules': 'making-an-app',
  'Your own data beside a structure': 'making-an-app',
  'Comparing six antibody formats': 'making-an-app',
  'Send it, or put it on the web': 'publishing',
  'A page that opens fast': 'publishing',
};

/** To a page of this Storybook. */
export const Page = (props: { to: string; children: string }): Child => (
  <a href={`./?path=/${props.to}`} target="_top">
    {props.children}
  </a>
);

/** To another guide, by its title. */
export const GuideLink = (props: { children: string }): Child => {
  const folder = Folders[props.children];
  if (!folder) throw new Error(`No folder is known for the guide "${props.children}"`);
  const id = props.children
    .toLowerCase()
    .replace(/[^a-z0-9]+/g, '-')
    .replace(/^-|-$/g, '');
  return (
    <a href={`./?path=/story/build-with-mol-${folder}-${id}--guide`} target="_top">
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
