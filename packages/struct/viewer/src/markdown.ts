/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The descriptions' Markdown host (viewer › Markdown): `@molstar/ui`'s `Markdown` given what the plugin's link table
// says of each link (plugin › Markdown: `readLink`). A command link runs its events' commands with origin `link`; a
// `#key` applies its step, and one to no step is inert ("No snapshot …"); a blocked or unknown link is muted text with
// its reason; a web link is the renderer's own (a new tab). `inert` (an editor's preview): links drawn, nothing run.
// The inline renderers: `color-swatch` and `color-palette`. A custom UI reuses it.

import { derive } from '@molstar/core/reactive';
import type { MarkdownHost, MarkdownLinkHandler, MarkdownLinkState } from '@molstar/ui/components/markdown/markdown';
import { defineStyles } from '@molstar/ui/styles/registry';
import type { LinkCommand, StructPlugin } from '@molstar/struct-plugin';
import { parseLinkArgs, placeRefs, readLink, refsOf } from '@molstar/struct-plugin/features/snapshots/links';
import { describedPictures } from './markdown-pictures.js';

// The inline renderers' look (viewer › Markdown): a swatch a squircle tile of the text's size with a hairline edge, a
// palette a bar a little longer, on the text's baseline.
defineStyles(
  'struct-viewer/markdown',
  `@layer msui.components {
  [data-md-swatch],
  [data-md-palette] {
    display: inline-block;
    height: 0.75em;
    vertical-align: baseline;
    border-radius: var(--msui-radius-sm);
    box-shadow: inset 0 0 0 1px var(--msui-line);
  }
  [data-md-swatch] {
    width: 0.75em;
    background: var(--md-swatch, transparent);
  }
  [data-md-palette] {
    width: 4em;
    background: var(--md-palette, transparent);
  }
}`,
);

export interface MarkdownHostOptions {
  /** Links drawn as links that run nothing (no click, no highlight): a description being written. */
  readonly inert?: boolean;
  /**
   * `policy`: a picture on the web is part of the text, read as a file's reads are (plugin › Security): what the policy
   * refuses, and what its server does not let a page read, is a link with why. Default: a link to it, never loaded. An
   * archive's own pictures show either way, each read as it comes near the view (`config.markdown.images`) and let go
   * of with the text that shows it.
   */
  readonly images?: 'policy';
}

/** `viewerSpec.markdown`'s default image bound (px): the text stays readable in a 340 px card. */
export const DefaultMaxImageHeight = 320;

const run = (plugin: StructPlugin, c: LinkCommand) =>
  (plugin.commands as unknown as UntypedRun).run(c.id, c.args, { origin: 'link', pressed: true });

/** A handler running each event's commands in order as `link`; `hoverOnly` without a click. */
function handler(plugin: StructPlugin, events: Events): MarkdownLinkHandler {
  const h = (event: 'click' | 'enter' | 'leave') => {
    // of the nodes it names, those there now: its text may be told before its scene is
    const list = (events[event] ?? []).map((c) => placeRefs(c, (name) => plugin.models.snapshots.placesOf(name)));
    if (!list.length || list.some((c, i) => refsOf(events[event]![i]).length && !refsOf(c).length)) return;
    void (async () => {
      for (const c of list) {
        const r = await run(plugin, c);
        if (!r.ok) break;
      }
    })();
  };
  return Object.assign(h, { hoverOnly: !events.click?.length });
}

const nothing: MarkdownLinkHandler = () => {};

type Events = Readonly<Partial<Record<'click' | 'enter' | 'leave', readonly LinkCommand[]>>>;

/** A `#key`'s key, URI-decoded; a malformed escape (`#100%`, typed half-way) is the key as written. */
function decodedKey(key: string): string {
  try {
    return decodeURIComponent(key);
  } catch {
    return key;
  }
}

/**
 * The host for one place that shows descriptions (the Story card, the editor's preview, Home's MolViewSpec
 * description): links read by the plugin's link table against its commands and `config.security.linkCommands`.
 */
export function createMarkdownHost(plugin: StructPlugin, options: MarkdownHostOptions = {}): MarkdownHost {
  const pictures = describedPictures(plugin, options.images === 'policy');
  const context = () => ({ commands: plugin.commands, linkCommands: plugin.config.security.linkCommands });
  return {
    link(href) {
      const r = readLink(href, context());
      switch (r.kind) {
        case 'web':
          return undefined;
        case 'snapshot': {
          const key = decodedKey(r.key);
          if (!plugin.models.snapshots.steps.value.some((s) => s.key === key))
            return { state: 'inert', reason: `No snapshot "${key}"` };
          return options.inert ? nothing : handler(plugin, { click: [{ id: 'snapshot.apply', args: { key } }] });
        }
        case 'blocked':
          return { state: 'blocked', reason: r.reason };
        case 'unknown':
          return { state: 'blocked', reason: `"${r.key}" is not a link this viewer runs` };
        case 'command': {
          // refs that resolve to nothing leave the link inert (EC-362); some resolving is enough, the command acts on those
          const refs = [...new Set(Object.values(r.events).flatMap((list) => (list ?? []).flatMap(refsOf)))];
          const run = options.inert ? nothing : handler(plugin, r.events);
          if (!refs.length) return run;
          const judged = (): MarkdownLinkHandler | MarkdownLinkState =>
            refs.some((name) => plugin.models.snapshots.placesOf(name).length)
              ? run
              : {
                  state: 'inert',
                  reason: `Nothing named ${refs.map((x) => `\`${x}\``).join(', ')} in this scene`,
                };
          // a step's text is told at once, its scene comes after: its links are judged by that one
          const { asked } = plugin.models.snapshots;
          return asked.value === undefined ? judged() : derive([asked], (key) => (key === undefined ? judged() : run));
        }
      }
    },
    image(src, alt) {
      if (!src.startsWith('!')) return pictures(src);
      const args = parseLinkArgs(src.slice(1));
      if (args?.has('color-swatch')) return swatch(args.get('color-swatch')!, alt);
      if (args?.has('color-palette-colors')) return palette(args);
      // an engine renderer this viewer does not draw: its alt text (EC-365)
      return document.createTextNode(alt);
    },
  };
}

/** A CSS color a description may name: a hex, or a name of letters (never a url or an expression). */
const safeColor = (c: string) => (/^#[0-9a-f]{3,8}$/i.test(c) || /^[a-z]+$/i.test(c) ? c : undefined);

/** `![](!color-swatch=#e66)`: a tile in the line, a hairline edge so white shows on white. */
function swatch(color: string, alt: string): Node {
  const c = safeColor(color.trim());
  const el = document.createElement('span');
  el.dataset.mdSwatch = '';
  el.setAttribute('role', 'img');
  el.setAttribute('aria-label', alt || color);
  if (c) el.style.setProperty('--md-swatch', c);
  return el;
}

/** `![](!color-palette-colors=a,b,c&color-palette-discrete)`: a bar of the colors, blended unless discrete. */
function palette(args: Map<string, string>): Node {
  const colors = (args.get('color-palette-colors') ?? '')
    .split(',')
    .map((c) => safeColor(c.trim()))
    .filter(Boolean);
  const el = document.createElement('span');
  el.dataset.mdPalette = '';
  el.setAttribute('role', 'img');
  el.setAttribute('aria-label', `Palette: ${colors.join(', ')}`);
  if (colors.length) {
    const n = colors.length;
    const stops = args.has('color-palette-discrete')
      ? colors.map((c, i) => `${c} ${(i / n) * 100}% ${((i + 1) / n) * 100}%`)
      : colors.map((c, i) => `${c} ${n > 1 ? (i / (n - 1)) * 100 : 0}%`);
    el.style.setProperty('--md-palette', `linear-gradient(to right, ${stops.join(', ')})`);
  }
  return el;
}

interface UntypedRun {
  run(id: string, args: object, options: { origin: 'link'; pressed: true }): Promise<{ readonly ok: boolean }>;
}
