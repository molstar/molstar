/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Safe links (`_spec/commands.md`, Commands › Links): a command link in a description and a snapshot's on-load commands
// run as origin `link`, and only commands flagged `safe` run (view effects and reads); `config.security.linkCommands`
// can only narrow the flagged set. An unsafe link stays text naming its command and never runs.

import type { CommandEffect } from '@molstar/ui/commands/types';
import type { StructOrigin } from './codes.js';

/** What the link rules read of a command definition. */
export interface LinkableCommand {
  readonly id: string;
  readonly effect?: CommandEffect;
  readonly safe?: boolean;
}

/** `config.security.linkCommands`: the flagged commands, or a narrower list (ids, or `area.*`). */
export type LinkCommands = readonly string[] | 'safe';

/** Command areas never safe for a link: settings and storage change what the person keeps. */
export const NeverSafe: readonly string[] = ['settings.', 'storage.'];

/** The effects a safe command may have: it views, reads or shows for a moment, never commits, writes or sends. */
export const SafeEffects: readonly CommandEffect[] = ['view', 'read', 'transient'];

export type LinkJudgement =
  | { readonly allowed: true }
  | { readonly allowed: false; readonly code: 'struct.security.link-refused'; readonly reason: string };

const listed = (id: string, list: readonly string[]) =>
  list.some((p) => (p.endsWith('.*') ? id.startsWith(p.slice(0, -1)) : p === id));

/**
 * Whether a link may run `id` (EC-284): only a command flagged `safe`, and in `linkCommands` when that is a list. The
 * reason names the command, as the description shows it: "runs `data.load-url`: not allowed from a description".
 */
export function checkLinkCommand(
  id: string,
  command: LinkableCommand | undefined,
  linkCommands: LinkCommands = 'safe',
): LinkJudgement {
  const refused = (why: string): LinkJudgement => ({
    allowed: false,
    code: 'struct.security.link-refused',
    reason: `runs \`${id}\`: ${why}`,
  });
  if (!command) return refused('no such command');
  if (!command.safe || NeverSafe.some((area) => id.startsWith(area))) return refused('not allowed from a description');
  if (linkCommands !== 'safe' && !listed(id, linkCommands)) return refused('not allowed by this viewer');
  return { allowed: true };
}

/** Origins of others' making: an address, a file, a link. */
const Others: readonly (StructOrigin | undefined)[] = ['url', 'file', 'link'];

/**
 * A run's check by its origin. What gives something out (`effect: 'output'`: an image, a file, an upload) is a
 * person's or the page's to ask for, never an address's, a file's or a link's, however its text is written; a `link`
 * run is a link's in all else too.
 */
export function checkRunOrigin(
  command: LinkableCommand,
  origin: StructOrigin | undefined,
  linkCommands: LinkCommands = 'safe',
): LinkJudgement {
  if (command.effect === 'output' && Others.includes(origin))
    return {
      allowed: false,
      code: 'struct.security.link-refused',
      reason: `runs \`${command.id}\`: a link or a file saves and sends nothing`,
    };
  return origin === 'link' ? checkLinkCommand(command.id, command, linkCommands) : { allowed: true };
}

/**
 * The conformance rule on the flag (the registry's suite runs it on every command): a `safe` command only views or
 * reads; a `commit` one may be safe only when it changes nothing but visibility (`visibilityOnly`, named by the suite);
 * `settings.*` and `storage.*` never are.
 */
export function checkSafeFlag(command: LinkableCommand, visibilityOnly = false): string | undefined {
  if (!command.safe) return undefined;
  // preferences and what is kept are the person's: never a description's to change, whatever their effect
  if (NeverSafe.some((area) => command.id.startsWith(area)))
    return `\`${command.id}\` is flagged safe but changes what the person keeps: a link may only view or read`;
  const effect = command.effect ?? 'commit';
  if (SafeEffects.includes(effect)) return undefined;
  if (effect === 'commit' && visibilityOnly) return undefined;
  return `\`${command.id}\` is flagged safe but its effect is ${effect}: a link may only view or read`;
}
