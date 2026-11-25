/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Markdown host of the Snapshots mock, as markdown.md says it is built: `readLink(href)` reads the engine's dialect
// (a `!key=value&…` link, `#key`, a web link) against the link table into what it does, and the host gives
// `@molstar/ui`'s `Markdown` a handler per event (every one a command with origin `link`), the inline renderers
// (`color-swatch`, `color-palette`), the archive's images and the policy's refusals. The plugin's part (the reader and
// the table) and the viewer's (the host, the renderers) are one file here; in the product they are
// `@molstar/struct-plugin`'s `readLink` and `@molstar/struct-viewer`'s `createMarkdownHost`. Deleted with the mock.

import type { MarkdownHost, MarkdownLinkEvent } from '@molstar/ui/components/markdown/markdown';
import type { CommandResult } from '../../support/fake-plugin.js';
import { refs } from './snapshots-data.js';

export type LinkEvents = Partial<Record<MarkdownLinkEvent, { id: string; args: Record<string, unknown> }>>;

/** What a link does (markdown.md, Every link runs a command). */
export type LinkRead =
  | { kind: 'command'; events: LinkEvents; inert?: string }
  | { kind: 'snapshot'; key: string }
  | { kind: 'web'; url: string }
  | { kind: 'blocked'; command: string; reason: string }
  | { kind: 'unknown'; key: string };

/** What the reader asks of the scene and the registry. */
export interface LinkWorld {
  hasCommand(id: string): boolean;
}

/** `config.security.linkCommands` (commands.md): what a description's link may run through `cmd=`. */
const safe = (id: string) =>
  /^(camera\.|highlight\.|audio\.)/.test(id) ||
  ['focus.set', 'focus.clear', 'snapshot.apply', 'selection.set'].includes(id);

const args = (text: string): [string, string][] =>
  text
    .split('&')
    .filter(Boolean)
    .map((pair) => {
      const i = pair.indexOf('=');
      const key = decodeURIComponent(i < 0 ? pair : pair.slice(0, i));
      return [key, i < 0 ? '' : decodeURIComponent(pair.slice(i + 1))];
    });

/** The target reader for a `Target` param's text form (selection.md): an address. */
const targetOf = (text: string) => ({ select: { address: text } });

const nodesOf = (names: readonly string[]) => names.filter((n) => refs[n]).map((n) => ({ node: refs[n].node }));

const highlight = (names: readonly string[]) => ({
  id: 'highlight.set',
  args: { channel: 'link', target: { select: { combine: 'union', of: nodesOf(names) } } },
});

/** Reads a description's link (markdown.md: the dialect, the table; a pure function, no DOM). */
export function readLink(href: string, world: LinkWorld): LinkRead {
  if (href.startsWith('#')) return { kind: 'snapshot', key: decodeURIComponent(href.slice(1)) };
  if (/^https?:/i.test(href)) return { kind: 'web', url: href };
  if (!href.startsWith('!')) return { kind: 'unknown', key: href };
  let pairs: [string, string][];
  try {
    pairs = args(href.slice(1));
  } catch {
    return { kind: 'unknown', key: href };
  }
  const get = (k: string) => pairs.find(([key]) => key === k)?.[1];
  const [key, value] = pairs[0] ?? ['', ''];
  const click = (id: string, a: Record<string, unknown> = {}): LinkRead => ({
    kind: 'command',
    events: { click: { id, args: a } },
  });
  switch (key) {
    case 'apply-snapshot':
      return { kind: 'snapshot', key: value };
    case 'next-snapshot':
      return click(value === '-1' ? 'snapshot.previous' : 'snapshot.next');
    case 'play-snapshots':
      return click('snapshot.play', { restart: true });
    case 'stop-animation':
      return click('snapshot.stop');
    case 'play-transition':
      return click('snapshot.play-transition');
    case 'center-camera':
      return click('camera.reset');
    case 'play-audio':
      return click('audio.play', { src: value });
    case 'toggle-audio':
      return click('audio.toggle', value ? { src: value } : {});
    case 'pause-audio':
      return click('audio.pause');
    case 'stop-audio':
      return click('audio.stop');
    case 'dispose-audio':
      return click('audio.close');
    case 'focus-refs':
    case 'highlight-refs': {
      const names = value.split(',').filter(Boolean);
      // Some resolving is enough; none leaves the link inert and muted (EC-362).
      const missing = names.filter((n) => !refs[n]);
      if (!nodesOf(names).length) return { kind: 'command', events: {}, inert: missing[0] ?? value };
      const target = { select: { combine: 'union', of: nodesOf(names) } };
      return key === 'focus-refs'
        ? click('focus.set', { target })
        : {
            kind: 'command',
            events: { enter: highlight(names), leave: { id: 'highlight.clear', args: { channel: 'link' } } },
          };
    }
    case 'query': {
      const target = { select: { query: value, language: get('lang') ?? 'mol-script' } };
      const actions = (get('action') ?? 'highlight').split(',');
      const events: LinkEvents = {};
      if (actions.includes('highlight')) {
        events.enter = { id: 'highlight.set', args: { channel: 'link', target } };
        events.leave = { id: 'highlight.clear', args: { channel: 'link' } };
      }
      if (actions.includes('focus'))
        events.click = { id: 'focus.set', args: { target, radius: Number(get('focus-radius') ?? 3) } };
      return { kind: 'command', events };
    }
    case 'cmd': {
      const id = value;
      // The product's commands the fake does not register (a removal, a load) are commands all the same.
      const exists = world.hasCommand(id) || /^(scene|data|session|history|export)\./.test(id);
      if (!safe(id)) return { kind: 'blocked', command: id, reason: exists ? 'not safe for links' : 'not a command' };
      const params = Object.fromEntries(
        pairs.slice(1).map(([k, v]) => [k, k === 'target' ? targetOf(v) : v]),
      ) as Record<string, unknown>;
      // A `cmd=` link runs on click; enter and leave only for `highlight.*`.
      if (id === 'highlight.set') {
        return {
          kind: 'command',
          events: {
            enter: { id, args: { channel: 'link', ...params } },
            leave: { id: 'highlight.clear', args: { channel: 'link' } },
          },
        };
      }
      return click(id, params);
    }
    default:
      // An engine extension's key with no row in the table: text with its key, never run through the engine (EC-363).
      return { kind: 'unknown', key };
  }
}

/**
 * The source with the links that cannot run as text naming what they would have done (EC-284, EC-363): the host's part
 * markdown.md gives it, which `MarkdownHost.link` cannot do by itself (gap noted in the stories).
 */
export function textifyLinks(source: string, world: LinkWorld): string {
  return source.replace(/(?<!!)\[([^\]]+)\]\((![^)\s]+)\)/g, (whole, text: string, href: string) => {
    const r = readLink(href, world);
    if (r.kind === 'blocked') return `${text} (\`${r.command}\`, ${r.reason})`;
    if (r.kind === 'unknown') return `${text} (\`${r.key}\`)`;
    return whole;
  });
}

// --- The inline renderers and the host ---

const stops: Record<string, string[]> = {
  turbo: ['#30123b', '#4662d7', '#36aaf9', '#1ae4b6', '#72fe5e', '#c7ef34', '#faba39', '#f66b19', '#ca2a04', '#7a0403'],
};

/** `color-swatch`: a 0.75 em squircle tile with a hairline edge, so white shows on white (markdown.md). */
function swatch(color: string): HTMLElement {
  const el = document.createElement('span');
  el.setAttribute('role', 'img');
  el.setAttribute('aria-label', color);
  // The renderer's own content in a description (a data color), not a control: sized by the text.
  el.style.cssText = `display: inline-block; width: 0.75em; height: 0.75em; vertical-align: -0.05em; border-radius: var(--msui-radius-md); corner-shape: var(--msui-corner-shape, round); background: ${color}; box-shadow: var(--msui-edge);`;
  return el;
}

/** `color-palette`: a bar of a named list or of given colors, `--msui-radius-sm` (markdown.md). */
function palette(a: Map<string, string>): HTMLElement | undefined {
  const name = a.get('color-palette-name');
  const colors = a.get('color-palette-colors')?.split(',') ?? (name ? stops[name] : undefined);
  if (!colors?.length) return undefined;
  const el = document.createElement('span');
  el.setAttribute('role', 'img');
  el.setAttribute('aria-label', name ?? 'palette');
  const w = Number(a.get('color-palette-width') ?? 120);
  const h = Number(a.get('color-palette-height') ?? 12);
  const discrete = a.has('color-palette-discrete');
  const fill = discrete
    ? `linear-gradient(to right, ${colors.map((c, i) => `${c} ${(100 * i) / colors.length}% ${(100 * (i + 1)) / colors.length}%`).join(', ')})`
    : `linear-gradient(to right, ${colors.join(', ')})`;
  el.style.cssText = `display: inline-block; width: ${w}px; height: ${h}px; max-width: 100%; vertical-align: middle; border-radius: var(--msui-radius-sm); background: ${fill}; box-shadow: var(--msui-edge);`;
  return el;
}

/** What the host asks of the mock: commands, the audio policy, the archive. */
export interface HostPlugin extends LinkWorld {
  run(id: string, args: Record<string, unknown>): CommandResult;
  /**
   * Told why a link did nothing: a failed run is an error in the stage's status line, its hint the muted detail
   * (visual-language.md B9).
   */
  say(text: string, kind: 'info' | 'warning' | 'error', options?: { detail?: string }): void;
  /** An archive's file as a data URI (an `.mvsx`'s image), after a read. */
  archiveImage(path: string): Promise<string | undefined>;
}

interface Pending {
  inert?: string;
  handler?: (event: MarkdownLinkEvent) => void;
}

export interface LinkMarks {
  host: MarkdownHost;
  /**
   * Marks the anchors the host claimed, as they come (a MutationObserver over `root`): an inert link muted with its
   * reason on hover, every command link reachable by the keyboard (focus is `enter`, blur is `leave`: markdown.md,
   * Keyboard and touch). Returns its end.
   */
  watch(root: HTMLElement): () => void;
}

/** `createMarkdownHost(plugin, { origin })` (markdown.md, Where Markdown is rendered). */
export function createMarkdownHost(plugin: HostPlugin, options: { preview?: boolean } = {}): LinkMarks {
  // Every link the renderer asks about, in document order: the next anchors it builds are theirs.
  const queue: Pending[] = [];
  const host: MarkdownHost = {
    link(href) {
      const read = readLink(href, plugin);
      // The editor's preview renders links and never runs them: no click, no hover highlight.
      if (options.preview || read.kind !== 'command') {
        queue.push({});
        return undefined;
      }
      const handler = (event: MarkdownLinkEvent) => {
        const e = read.events[event];
        if (!e) return;
        const r = plugin.run(e.id, e.args);
        if (!r.ok && event === 'click') plugin.say(r.message, 'error', { detail: r.hint });
      };
      queue.push({ inert: read.inert, handler });
      return handler;
    },
    image(src, alt) {
      if (src.startsWith('!')) {
        const a = new Map(args(src.slice(1)));
        if (a.has('color-swatch')) return swatch(a.get('color-swatch')!);
        if ([...a.keys()].some((k) => k.startsWith('color-palette'))) return palette(a) ?? document.createTextNode(alt);
        // An inline renderer no extension provides (an engine React renderer): its alt text (EC-365).
        return document.createTextNode(alt);
      }
      if (/^archive\//.test(src)) return plugin.archiveImage(src);
      // Anything else: the renderer's own handling, a link to the address under its alt text (EC-285).
      return undefined;
    },
  };
  const mark = (root: HTMLElement) => {
    for (const a of root.querySelectorAll<HTMLAnchorElement>('a:not([data-link])')) {
      const p = queue.shift();
      a.dataset.link = p?.handler ? (p.inert ? 'inert' : 'command') : 'plain';
      if (!p?.handler) continue;
      if (p.inert) {
        a.setAttribute('aria-disabled', 'true');
        a.dataset.tip = `Nothing named \`${p.inert}\` in this scene`;
        // gap: Markdown has no inert state; muted by hand here.
        a.style.opacity = '0.55';
        a.style.textDecoration = 'none';
        a.style.cursor = 'default';
        continue;
      }
      a.addEventListener('focus', () => p.handler?.('enter'));
      a.addEventListener('blur', () => p.handler?.('leave'));
    }
  };
  return {
    host,
    watch(root) {
      const observer = new MutationObserver(() => mark(root));
      observer.observe(root, { childList: true, subtree: true });
      mark(root);
      return () => observer.disconnect();
    },
  };
}
