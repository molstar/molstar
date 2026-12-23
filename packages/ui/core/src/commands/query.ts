/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What typed text matches (commands §4.3): suggested and recent commands, fuzzy matches with presets (equal ones by
// priority), a direct alias with its tail.

import { compareFits, fitOf, isExact, type TextFit, withoutScattered } from '../text/match.js';
import { runsAtOnce } from './arguments.js';
import type { CommandDefinition, CommandPreset } from './types.js';

export interface CommandMatch<Ctx> {
  command: CommandDefinition<Ctx>;
  /** Why it cannot run now, if it cannot. */
  blocked?: string;
  /** A toggle's state now (commands §2.6); absent for a command that has none. */
  on?: boolean;
  /** The way in it was found by, if one: opened with `open(id, { preset: preset.id })`. */
  preset?: CommandPreset;
}

export interface CommandQuery<Ctx> {
  /** When nothing is typed: the commands whose priority is above 0 now, highest first (registration order on a tie). */
  suggested: CommandMatch<Ctx>[];
  /** Recently used, most recent first, when nothing is typed (the suggested ones not again). */
  recent: CommandMatch<Ctx>[];
  /** Best first when something is typed; every other command, in order, when nothing is. */
  matches: CommandMatch<Ctx>[];
  /** The text starts with a command's alias and goes on: that command, and the rest as its tail. */
  direct?: CommandMatch<Ctx> & { tail: string };
}

/** What a query reads besides the commands. */
export interface QuerySource<Ctx> {
  recents: readonly string[];
  byId: ReadonlyMap<string, CommandDefinition<Ctx>>;
  match(command: CommandDefinition<Ctx>, preset?: CommandPreset): CommandMatch<Ctx>;
  presets(command: CommandDefinition<Ctx>): readonly CommandPreset[];
  /** The command's priority now (commands §4.3; 0 when it declares none). */
  priority(command: CommandDefinition<Ctx>): number;
  /** Which it is asked of (a group's), before anything is ranked or left out; every listed one without. */
  within?(command: CommandDefinition<Ctx>): boolean;
}

export function aliases(c: { alias?: string | readonly string[] }): readonly string[] {
  return c.alias === undefined ? [] : typeof c.alias === 'string' ? [c.alias] : c.alias;
}

/** What a row says of a command, or of one of its ways in: the preset's words after the command's, or alone. */
export function rowTitle(c: { title: string }, preset?: Pick<CommandPreset, 'title' | 'alone'>): string {
  if (!preset) return c.title;
  return preset.alone ? preset.title : `${c.title.replace(/…$/, '')} ${preset.title}`;
}

/** Whether the menu may list it (commands §4.3). */
export function isListed(c: CommandDefinition<any>): boolean {
  return c.listed !== false;
}

export function queryCommands<Ctx>(
  commands: readonly CommandDefinition<Ctx>[],
  text: string,
  source: QuerySource<Ctx>,
): CommandQuery<Ctx> {
  const { within } = source;
  const all = commands.filter((c) => isListed(c) && (!within || within(c)));
  const q = text.trim();
  const lower = text.toLowerCase().trimStart().replace(/\s+/g, ' ');
  const direct = directAlias(all, lower, source);
  if (direct) {
    const tail = collapse(text)
      .slice(direct.alias.length + 1)
      .trim();
    const match = source.match(direct.command);
    // A blocked one keeps the other ways in sight: what the whole text matches.
    const others = match.blocked ? ranked(all, q, source).filter((m) => m.command !== direct.command) : [];
    return { suggested: [], recent: [], matches: [match, ...others], direct: { ...match, tail } };
  }
  if (!q) {
    const seen = new Set<string>();
    const suggested = all
      .map((c, i) => ({ c, i, p: source.priority(c) }))
      .filter((x) => x.p > 0)
      .sort((a, b) => b.p - a.p || a.i - b.i)
      .map((x) => {
        seen.add(x.c.id);
        return source.match(x.c);
      });
    const recent: CommandMatch<Ctx>[] = [];
    for (const id of source.recents) {
      const c = source.byId.get(id);
      if (c && isListed(c) && (!within || within(c)) && !seen.has(id)) {
        seen.add(id);
        recent.push(source.match(c));
      }
    }
    return { suggested, recent, matches: all.filter((c) => !seen.has(c.id)).map((c) => source.match(c)) };
  }
  return { suggested: [], recent: [], matches: ranked(all, q, source) };
}

/** The text with its runs of space as one, its start trimmed (as the alias is compared). */
function collapse(text: string): string {
  return text.trimStart().replace(/\s+/g, ' ');
}

/**
 * The command whose alias the text starts with and goes on past: the longest alias that fits, and among commands
 * sharing it one that can run. None while the text is still the start of a title or an alias ("focus on" of "Focus
 * on…", "add scene" of "add scene"): that is a query, not a command with arguments. None either when the whole text
 * names another command (commands §4.3): "fetch plot" is Fetch the plot, not Download sample's "fetch" with "plot".
 */
function directAlias<Ctx>(
  all: readonly CommandDefinition<Ctx>[],
  lower: string,
  source: QuerySource<Ctx>,
): { command: CommandDefinition<Ctx>; alias: string } | undefined {
  const typed = lower.trimEnd();
  for (const c of all) {
    if (c.title.toLowerCase().replace(/…$/, '').startsWith(typed)) return undefined;
    for (const a of aliases(c)) if (a.toLowerCase().startsWith(typed)) return undefined;
  }
  let best: { command: CommandDefinition<Ctx>; alias: string } | undefined;
  let bestRuns = false;
  for (const c of all) {
    // one that runs at once reads no words
    if (runsAtOnce(c)) continue;
    for (const alias of aliases(c)) {
      const a = alias.toLowerCase();
      if (!lower.startsWith(`${a} `) || typed.length <= a.length) continue;
      const longer = !best || a.length > best.alias.length;
      if (!longer && a.length < (best?.alias.length ?? 0)) continue;
      const runs = !source.match(c).blocked;
      if (longer || (!bestRuns && runs)) {
        best = { command: c, alias: a };
        bestRuns = runs;
      }
    }
  }
  if (best && namesAnother(all, best.command, typed, typed.slice(best.alias.length).trim())) return undefined;
  return best;
}

/**
 * Whether the whole text names a command other than `direct`: it fuzzy-matches that one's title or an alias, and the
 * words after the alias start one of its words ("load mvs": Load MultiViewSpec; "download s-102" names none).
 */
function namesAnother<Ctx>(
  all: readonly CommandDefinition<Ctx>[],
  direct: CommandDefinition<Ctx>,
  typed: string,
  rest: string,
): boolean {
  const first = rest[0];
  if (!first) return false;
  const starts = (t: string) =>
    t
      .toLowerCase()
      .split(/[\s._:-]+/)
      .some((w) => w.startsWith(first));
  for (const c of all) {
    if (c === direct) continue;
    for (const t of [c.title, ...aliases(c)]) if (fitOf(t, typed) && starts(t)) return true;
  }
  return false;
}

/**
 * Commands whose title or an alias fuzzy-matches the text, best first, and their presets that the text says more about
 * than the command alone (by the preset's title, its words, or both titles).
 */
function ranked<Ctx>(all: readonly CommandDefinition<Ctx>[], q: string, source: QuerySource<Ctx>): CommandMatch<Ctx>[] {
  const fit = (text: string) => fitOf(text, q);
  /** The better of the two; the first where they fit alike. */
  const better = (a: TextFit | undefined, b: TextFit | undefined) => (a && (!b || compareFits(a, b) <= 0) ? a : b);
  const hits: { c: CommandDefinition<Ctx>; p?: CommandPreset; fit: TextFit; alias?: boolean }[] = [];
  for (const c of all) {
    const named = fit(c.title);
    let own = named;
    for (const a of aliases(c)) own = better(own, fit(a));
    if (own) hits.push({ c, fit: own, ...(own !== named ? { alias: true } : {}) });
    for (const p of source.presets(c)) {
      const said = p.joined ? undefined : fit(p.title);
      let way = said;
      for (const k of p.keywords ?? []) way = better(way, fit(k));
      const both = fit(`${c.title} ${p.title}`);
      // a value's row (`joined`) is found by the command's words first ("place bel"), never by the value alone
      const first = q.trim().split(/\s+/)[0];
      if (p.joined ? both && [c.title, ...aliases(c)].some((t) => fitOf(t, first)) : way || (!own && both)) {
        const best = better(better(said, both), way)!;
        hits.push({ c, p, fit: best, ...(best !== said && best !== both ? { alias: true } : {}) });
      }
    }
  }
  // The title itself first, then better fits, by tier, then by score within it (text §1); of those that fit alike, a title before another name,
  // then by priority (what matters now first), then categories together, in the order they were registered, then in the
  // order registered within one.
  const categories = new Map<string, number>();
  for (const c of all) if (!categories.has(c.category)) categories.set(c.category, categories.size);
  const priorities = new Map<CommandDefinition<Ctx>, number>();
  const priority = (c: CommandDefinition<Ctx>) => {
    let p = priorities.get(c);
    if (p === undefined) priorities.set(c, (p = source.priority(c)));
    return p;
  };
  const found = [...withoutScattered(hits)].map((x) => ({ ...x, exact: isExact(rowTitle(x.c, x.p), q) }));
  found.sort(
    (a, b) =>
      Number(!!b.exact) - Number(!!a.exact) ||
      compareFits(a.fit, b.fit) ||
      Number(!!a.alias) - Number(!!b.alias) ||
      priority(b.c) - priority(a.c) ||
      (categories.get(a.c.category) ?? 0) - (categories.get(b.c.category) ?? 0),
  );
  return found.map((x) => source.match(x.c, x.p));
}
