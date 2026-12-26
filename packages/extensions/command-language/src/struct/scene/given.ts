/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { ViewIssue } from '@molstar/struct-plugin/mvs';
import { type Diagnostic, positionOf } from '../../language/diagnostics.js';
import type { GivenFile } from '../scripts.js';
import type { ScriptFile } from '../stub.js';

// What a page gives with a script, and what it is told of it (_spec §12): for a scene and for `run`.

export const Invalid = 'command-language.invalid';

export const readGiven = (given: readonly GivenFile[]): Promise<ScriptFile[]> =>
  Promise.all(
    given.map(async (f) => {
      const data = 'data' in f ? f.data : new Uint8Array(await f.arrayBuffer());
      return { name: f.name, bytes: typeof data === 'string' ? new TextEncoder().encode(data) : data };
    }),
  );

const Last = new WeakMap<StructPlugin, Promise<unknown>>();

/** The page's scripts on a plugin, a scene's and `run`'s, one after the other as it called them. */
export function inTurn<T>(plugin: StructPlugin, work: () => Promise<T>): Promise<T> {
  const last = Last.get(plugin);
  const done = last ? last.then(work) : work();
  Last.set(
    plugin,
    done.catch(() => undefined),
  );
  return done;
}

/** Where a file that is not given is: beside the page (a page with no address has no folder). */
export const pageFolder = () => globalThis.document?.baseURI ?? 'about:blank';

export const lineAt = (text: string, offset: number) => positionOf(text, offset).line;

/** With no full stop: what prints an issue puts one before the hint. */
const lineSays = (line: number, message: string) => `line ${line}: ${message.replace(/\.$/, '')}`;

/** What only an app has: its panels and menus. */
const Panel = /\bpanels?\b(?! are the viewer)|\b(?:from|in) the (?:\w+ )?menus?\b/i;
/** An option of the load's command, for which a text has no word. */
const Option = /\{ (?:provider|source): /;

/** A text without what a page cannot follow: such a sentence goes, or its part after a colon. */
const inPage = (text: string) =>
  text
    .split(/(?<=[.;]) (?=\S)/)
    .map((s) => (Option.test(s) ? '' : Panel.test(s) ? s.slice(0, Math.max(0, s.lastIndexOf(': '))) : s))
    .filter(Boolean)
    .join(' ')
    // (the first of its choices gone)
    .replace(/\. Or /, ', or ')
    .replace(/;$/, '');

function issue(code: string, message: string, hint = ''): ViewIssue {
  const toDo = inPage(hint);
  return { code, message: inPage(message) || message, ...(toDo ? { hint: toDo } : {}) };
}

type Failure = Pick<StructResult & { ok: false }, 'message' | 'hint' | 'detail'>;

/** An issue for each line that did not read, or the one that failed. */
export function issuesOf(r: Failure, text: string): ViewIssue[] {
  const { code = Invalid, data } = r.detail ?? {};
  const all = (data as { diagnostics?: readonly Diagnostic[] } | undefined)?.diagnostics ?? [];
  const errors = all.filter((d) => d.severity === 'error');
  if (!errors.length) return [issue(code, r.message, r.hint)];
  return errors.map(({ at, message, hint }) => issue(Invalid, lineSays(lineAt(text, at.from), message), hint));
}

/** What a line that ran warns of. */
export const hintOf = (line: number, message: string, hint?: string): ViewIssue => ({
  ...issue(Invalid, lineSays(line, message), hint),
  isHint: true,
});
