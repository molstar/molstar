/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Descriptions in the engine's Markdown dialect: every link read through the link table to a command (origin `link`),
// images and audio through the policy, extensions' links. Follows the markdown design (with the security design, Links).

import type { ReadonlyState } from '@molstar/core/reactive';
import type { StructCommandContext } from './commands.js';

export type LinkTrigger = 'click' | 'enter' | 'leave';

/** One command a link's event runs: what the host runs with origin `link` (`snapshot.apply`'s `onLoad`). */
export interface LinkCommand {
  readonly id: string;
  readonly args: Readonly<Record<string, unknown>>;
}

/** What `readLink(href)` makes of a link: no DOM, the same for a custom UI and a test. */
export type ParsedLink =
  | { kind: 'command'; events: Partial<Record<LinkTrigger, readonly LinkCommand[]>> }
  | { kind: 'snapshot'; key: string }
  | { kind: 'web'; url: string }
  /** A `cmd=` link to an unsafe command: muted text, the reason in its tooltip. */
  | { kind: 'blocked'; command: string; reason: string }
  | { kind: 'unknown'; key: string };

/** `@molstar/struct-plugin`: parse the engine's `!key=value&…` dialect and match it against the link table. */
export declare function readLink(href: string): ParsedLink;

/** An extension's row of the link table (`StructExtension.links`): its link runs one of its commands. */
export interface LinkContribution {
  key: string;
  events: readonly LinkTrigger[];
  map(args: Readonly<Record<string, string>>, ctx: StructCommandContext): { id: string; args: object };
}

/** `plugin.models.audio`: the one player of descriptions; started only by a gesture. */
export interface AudioModel {
  readonly src: ReadonlyState<string | undefined>;
  readonly state: ReadonlyState<'idle' | 'loading' | 'playing' | 'paused' | 'failed'>;
  readonly time: ReadonlyState<number>;
  readonly duration: ReadonlyState<number | undefined>;
}
