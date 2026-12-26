/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The descriptions' links (plugin › Markdown): one dialect, the engine's. `readLink(href)` reads a link into what it
// does, every event a command of the link table, run by the host with origin `link` (only `safe` commands run; the
// engine's own `tryExecute` is never called). `#key` applies a step; `https:` opens a page; `!k=v&…` is an engine
// action or `!cmd=<id>&<param>=<text>`.

import type { CommandDefinition } from '@molstar/ui/commands/types';
import { definitionOf } from '../../commands/adapter.js';
import type { StructCommandContext } from '../../commands/types.js';
import { checkLinkCommand, type LinkCommands } from '../../security/links.js';

export type { DescribedPicture } from './model.js';

export type LinkEvent = 'click' | 'enter' | 'leave';

/** One command a link's event runs. */
export interface LinkCommand {
  readonly id: string;
  readonly args: Readonly<Record<string, unknown>>;
}

export type LinkReading =
  | { readonly kind: 'command'; readonly events: Readonly<Partial<Record<LinkEvent, readonly LinkCommand[]>>> }
  | { readonly kind: 'snapshot'; readonly key: string }
  | { readonly kind: 'web'; readonly url: string }
  | { readonly kind: 'blocked'; readonly command: string; readonly reason: string }
  | { readonly kind: 'unknown'; readonly key: string };

/** What a link is judged against: the registered commands and `config.security.linkCommands`. */
export interface LinkContext {
  readonly commands?: { readonly commands: { readonly value: readonly CommandDefinition<StructCommandContext>[] } };
  readonly linkCommands?: LinkCommands;
  /** `config.markdown.focusRadius`: a query link's focus when it gives none (3 Å). */
  readonly focusRadius?: number;
}

/**
 * `!a=1&b=2` as its arguments, URI-decoded; undefined for a malformed escape. A part written encoded whole
 * (`play-audio%3Dhttps%3A…`, a story's `encodeURIComponent` of its link) is decoded first, then split at its first `=`,
 * as the engine reads it.
 */
export function parseLinkArgs(text: string): Map<string, string> | undefined {
  const out = new Map<string, string>();
  for (const part of text.split('&')) {
    if (!part) continue;
    try {
      const eq = part.indexOf('=');
      if (eq < 0) {
        const whole = decodeURIComponent(part);
        const at = whole.indexOf('=');
        out.set(at < 0 ? whole : whole.slice(0, at), at < 0 ? '' : whole.slice(at + 1));
      } else out.set(decodeURIComponent(part.slice(0, eq)), decodeURIComponent(part.slice(eq + 1)));
    } catch {
      return undefined;
    }
  }
  return out;
}

const refsTarget = (refs: string | readonly string[]) => ({
  select: {
    combine: 'union',
    of: (typeof refs === 'string' ? refs.split(',') : refs)
      .map((r) => r.trim())
      .filter(Boolean)
      .map((node) => ({ node })),
  },
});

/** The names a command's refs target has (`focus-refs`, `highlight-refs`: a union of `{ node }`), none for any other. */
export function refsOf(command: LinkCommand): string[] {
  const select = (command.args.target as { select?: { combine?: string; of?: unknown[] } } | undefined)?.select;
  if (select?.combine !== 'union' || !Array.isArray(select.of)) return [];
  const names = select.of.flatMap((p) => {
    const { node } = (p ?? {}) as { node?: unknown };
    return typeof node === 'string' ? [node] : [];
  });
  return names.length === select.of.length ? names : [];
}

/** The command with the scene's nodes in place of the names its refs are; those that name nothing are left out. */
export function placeRefs(command: LinkCommand, placesOf: (name: string) => readonly string[]): LinkCommand {
  const names = refsOf(command);
  if (!names.length) return command;
  const nodes = [...new Set(names.flatMap(placesOf))];
  return { ...command, args: { ...command.args, target: refsTarget(nodes) } };
}

/** The link table: an engine action's arguments as each event's commands (or undefined: no row). */
function table(args: Map<string, string>, ctx: LinkContext): Partial<Record<LinkEvent, LinkCommand[]>> | undefined {
  const c = (id: string, a: Record<string, unknown> = {}): LinkCommand => ({ id, args: a });
  const registered = ctx.commands?.commands.value;
  /** The Focus feature's; a composition without it (a page that tells a story) moves the camera there and no more. */
  const focus = (target: unknown, how: object = {}) =>
    registered && !registered.some((d) => d.id === 'focus.set')
      ? c('camera.frame', { target })
      : c('focus.set', { target, ...how });
  if (args.has('cmd')) {
    const id = args.get('cmd')!;
    const params: Record<string, unknown> = {};
    for (const [k, v] of args) if (k !== 'cmd') params[k] = v;
    // enter and leave only for highlights: a description's hover runs nothing else
    if (id.startsWith('highlight.'))
      return { enter: [c(id, params)], leave: [c('highlight.clear', { channel: 'link' })], click: [c(id, params)] };
    return { click: [c(id, params)] };
  }
  if (args.has('apply-snapshot')) return { click: [c('snapshot.apply', { key: args.get('apply-snapshot') })] };
  if (args.has('next-snapshot'))
    return { click: [c(args.get('next-snapshot') === '-1' ? 'snapshot.previous' : 'snapshot.next')] };
  if (args.has('play-snapshots')) return { click: [c('snapshot.play', { restart: true })] };
  if (args.has('stop-animation')) return { click: [c('snapshot.stop')] };
  if (args.has('play-transition')) return { click: [c('snapshot.play-transition')] };
  if (args.has('center-camera')) return { click: [c('camera.reset')] };
  if (args.has('focus-refs') || args.has('highlight-refs')) {
    // (one link often says both: a hover lights them, a press goes there)
    const out: Partial<Record<LinkEvent, LinkCommand[]>> = {};
    if (args.has('highlight-refs')) {
      out.enter = [c('highlight.set', { channel: 'link', target: refsTarget(args.get('highlight-refs')!) })];
      out.leave = [c('highlight.clear', { channel: 'link' })];
    }
    if (args.has('focus-refs')) out.click = [focus(refsTarget(args.get('focus-refs')!))];
    return out;
  }
  if (args.has('query')) {
    const target = { select: { query: args.get('query'), language: args.get('lang') ?? 'mol-script' } };
    const action = (args.get('action') ?? 'highlight').split(',');
    const out: Partial<Record<LinkEvent, LinkCommand[]>> = {};
    if (action.includes('highlight')) {
      out.enter = [c('highlight.set', { channel: 'link', target })];
      out.leave = [c('highlight.clear', { channel: 'link' })];
    }
    if (action.includes('focus')) {
      const radius = Number(args.get('focus-radius') ?? ctx.focusRadius ?? 3);
      out.click = [focus(target, { radius })];
    }
    return out;
  }
  if (args.has('play-audio')) return { click: [c('audio.play', { src: args.get('play-audio') })] };
  if (args.has('toggle-audio'))
    return { click: [c('audio.toggle', args.get('toggle-audio') ? { src: args.get('toggle-audio') } : {})] };
  if (args.has('pause-audio')) return { click: [c('audio.pause')] };
  if (args.has('stop-audio')) return { click: [c('audio.stop')] };
  if (args.has('dispose-audio')) return { click: [c('audio.close')] };
  return undefined;
}

/** What a link would do by the table alone, its commands not judged (what the table says; `readLink` judges). */
export function readLinkEvents(href: string, ctx: LinkContext = {}): LinkReading {
  const h = href.trim();
  if (h.startsWith('#')) return { kind: 'snapshot', key: h.slice(1) };
  // (`http:` too: a person presses it, and it opens a tab; what is read without a press stays with the read policy)
  if (/^https?:\/\//i.test(h)) return { kind: 'web', url: h };
  if (!h.startsWith('!')) return { kind: 'unknown', key: h.split(/[:?#/]/)[0] ?? h };
  const args = parseLinkArgs(h.slice(1));
  if (!args) return { kind: 'unknown', key: 'malformed' };
  const events = table(args, ctx);
  if (!events) return { kind: 'unknown', key: [...args.keys()][0] ?? '' };
  return { kind: 'command', events };
}

/**
 * What a link does: its events' commands, each judged by the `safe` rule against the registered commands; a step, a
 * page, or nothing known. Without the commands to judge by, a command link is blocked: it fails closed.
 */
export function readLink(href: string, ctx: LinkContext = {}): LinkReading {
  const r = readLinkEvents(href, ctx);
  if (r.kind !== 'command') return r;
  const registered = ctx.commands?.commands.value;
  for (const list of Object.values(r.events)) {
    for (const cmd of list ?? []) {
      if (!registered)
        return { kind: 'blocked', command: cmd.id, reason: `runs \`${cmd.id}\`: no commands to judge it by` };
      const def = registered.find((d) => d.id === cmd.id);
      const command = def ? (definitionOf(def) ?? { id: def.id }) : undefined;
      const j = checkLinkCommand(cmd.id, command, ctx.linkCommands);
      if (!j.allowed) return { kind: 'blocked', command: cmd.id, reason: j.reason };
    }
  }
  return r;
}

/** A snapshot's on-load commands (v5's `onLoadMarkdownCommands`) through the same table: what a host runs as `link`. */
export function readOnLoad(
  commands: Readonly<Record<string, unknown>> | undefined,
  ctx: LinkContext = {},
): LinkCommand[] {
  if (!commands || !Object.keys(commands).length) return [];
  const args = new Map(Object.entries(commands).map(([k, v]) => [k, v === true ? '' : String(v)]));
  const href = `!${[...args].map(([k, v]) => `${encodeURIComponent(k)}=${encodeURIComponent(v)}`).join('&')}`;
  const r = readLink(href, ctx);
  return r.kind === 'command' ? [...(r.events.click ?? [])] : [];
}
