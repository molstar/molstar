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

import type { MarkdownHost, MarkdownLinkHandler, MarkdownLinkState } from '@molstar/ui/components/markdown/markdown';
import { defineStyles } from '@molstar/ui/styles/registry';
import type { StructPlugin } from '@molstar/struct-plugin';
import { type LinkCommand, parseLinkArgs, readLink } from '@molstar/struct-plugin/features/snapshots/links';
import { ViewerRoot } from './theme.js';

// The inline renderers' look (viewer › Markdown): a swatch a squircle tile of the text's size with a hairline edge, a
// palette a bar a little longer, on the text's baseline.
const R = `[${ViewerRoot}]`;
defineStyles(
  'struct-viewer/markdown',
  `@layer msui.components {
  ${R} [data-md-swatch],
  ${R} [data-md-palette] {
    display: inline-block;
    height: 0.75em;
    vertical-align: baseline;
    border-radius: var(--msui-radius-sm);
    box-shadow: inset 0 0 0 1px var(--msui-line);
  }
  ${R} [data-md-swatch] {
    width: 0.75em;
    background: var(--md-swatch, transparent);
  }
  ${R} [data-md-palette] {
    width: 4em;
    background: var(--md-palette, transparent);
  }
}`,
);

export interface MarkdownHostOptions {
  /** Links drawn as links that run nothing (no click, no highlight): a description being written. */
  readonly inert?: boolean;
}

/** `viewerSpec.markdown`'s default image bound (px): the text stays readable in a 340 px card. */
export const DefaultMaxImageHeight = 320;

const run = (plugin: StructPlugin, c: LinkCommand) =>
  (plugin.commands as unknown as UntypedRun).run(c.id, c.args, { origin: 'link' });

/** A handler running each event's commands in order as `link`; `hoverOnly` without a click. */
function handler(
  plugin: StructPlugin,
  events: Readonly<Partial<Record<'click' | 'enter' | 'leave', readonly LinkCommand[]>>>,
): MarkdownLinkHandler {
  const h = (event: 'click' | 'enter' | 'leave') => {
    const list = events[event];
    if (!list?.length) return;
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

/** The nodes a link's commands name as refs (`focus-refs`, `highlight-refs`: a union of `{ node }`), each once. */
function refsOf(events: Events): string[] {
  const out = new Set<string>();
  for (const list of Object.values(events))
    for (const c of list ?? []) for (const n of refNodes(c.args.target)) out.add(n.node);
  return [...out];
}

/** The `{ node }` parts of a refs target (a union), none for any other target. */
function refNodes(target: unknown): { node: string }[] {
  const select = (target as { select?: { combine?: string; of?: unknown[] } } | undefined)?.select;
  if (select?.combine !== 'union' || !Array.isArray(select.of)) return [];
  const nodes = select.of.filter((p): p is { node: string } => typeof (p as { node?: unknown })?.node === 'string');
  return nodes.length === select.of.length ? nodes : [];
}

/** The commands with their refs' targets cut to the nodes in `live` (what resolves). */
function onlyRefs(events: Events, live: ReadonlySet<string>): Events {
  const out: Partial<Record<'click' | 'enter' | 'leave', LinkCommand[]>> = {};
  for (const [event, list] of Object.entries(events) as [keyof Events, readonly LinkCommand[]][]) {
    out[event] = list.map((c) => {
      const nodes = refNodes(c.args.target);
      if (!nodes.length) return c;
      const target = { select: { combine: 'union', of: nodes.filter((n) => live.has(n.node)) } };
      return { ...c, args: { ...c.args, target } };
    });
  }
  return out;
}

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
  const context = () => ({ commands: plugin.commands, linkCommands: plugin.config.security.linkCommands });
  return {
    link(href): MarkdownLinkHandler | MarkdownLinkState | undefined {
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
          const refs = refsOf(r.events);
          const live = refs.filter((ref) => plugin.models.scene.get(ref));
          if (refs.length && !live.length)
            return { state: 'inert', reason: `Nothing named ${refs.map((x) => `\`${x}\``).join(', ')} in this scene` };
          if (options.inert) return nothing;
          return handler(plugin, live.length < refs.length ? onlyRefs(r.events, new Set(live)) : r.events);
        }
      }
    },
    image(src, alt) {
      if (!src.startsWith('!')) return undefined;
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
  run(id: string, args: object, options: { origin: 'link' }): Promise<{ readonly ok: boolean }>;
}
