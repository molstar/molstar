/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The credentials an address holds, its own and those of an address inside it: no file is written with them.

/** An address without its credentials, nor those of an address inside it (a proxy's). */
export const withoutPassword = (address: string): string =>
  withoutBare(address.replace(/^((?:https?|wss?|ftp):[\\/]*)[^\\/?#]*@/i, '$1').replace(Inside, '$1'));

/**
 * The credentials of an address inside one (`//user:P@host` after `:` or `=`), as it is or encoded, however often.
 */
const Inside = /((?::|=|%(?:25)*3[AD])(?:\/|%(?:25)*2F){2})(?:(?!%(?:25)*(?:2F|3F|23|26))[^/?#&])*(?:@|%(?:25)*40)/gi;

/** A sign as it is or encoded, however often. */
const sign = (plain: string, hex: string) => `(?:${plain}|%(?:25)*${hex})`;
const Colon = sign(':', '3A');
/** What ends a part of an address: a password goes on to there, as it is or encoded. */
const Ends = /[/?#&]|%(?:25)*(?:2F|3F|23|26)/gi;
const At = new RegExp(sign('@', '40'), 'gi');
const Equals = new RegExp(sign('=', '3D'), 'gi');
const Scheme = new RegExp(`https?${Colon}`, 'iy');
/** `user:`, not a mail address's `mailto:me@`. */
const User = new RegExp(`(?!mailto${Colon})(?:(?!%(?:25)*(?:2F|3F|23|26|3D|3A))[^/?#&=:@])*${Colon}`, 'iy');
/** A host's name: not `18.2.0` (`npm:react@18.2.0`), nor a word (`12:30@noon`). */
const Host = '(?:localhost|(?:[\\w-]+\\.)+[a-z][\\w-]*|\\d+(?:\\.\\d+){3})(?![\\w.-])';
const AnyHost = new RegExp(Host, 'iy');
/** One with a path or a port after it, which says that it is an address. */
const AddressHost = new RegExp(`${Host}${sign('[:/]', '(?:3A|2F)')}`, 'iy');

/** Where a match of `sticky` at `from` ends. */
const endOf = (sticky: RegExp, text: string, from: number): number | undefined => {
  sticky.lastIndex = from;
  return sticky.test(text) ? sticky.lastIndex : undefined;
};

interface Part {
  readonly from: number;
  readonly to: number;
  /** The last `@` before a host, and before one that is an address: where the credentials end, for a password may hold `@`. */
  readonly any?: RegExpExecArray;
  readonly address?: RegExpExecArray;
}

/** The parts of an address that hold an `@` before a host. */
function* partsOf(text: string): Generator<Part> {
  const ats = [...text.matchAll(At)];
  if (!ats.length) return;
  const ends = [...text.matchAll(Ends)].map((m) => [m.index, m.index + m[0].length]);
  ends.push([text.length, text.length]);
  let from = 0;
  let k = 0;
  for (const [to, next] of ends) {
    let any: RegExpExecArray | undefined;
    let address: RegExpExecArray | undefined;
    for (; k < ats.length && ats[k].index < to; k++) {
      const host = ats[k].index + ats[k][0].length;
      if (endOf(AnyHost, text, host) === undefined) continue;
      any = ats[k];
      if (endOf(AddressHost, text, host) !== undefined) address = any;
    }
    if (any) yield { from, to, any, ...(address ? { address } : {}) };
    from = next;
  }
}

/** Where the credentials from `from` to `at` end: a user before a `:`, then anything. */
function credentials(text: string, from: number, at: RegExpExecArray | undefined): number | undefined {
  const colon = at && endOf(User, text, from);
  return colon !== undefined && colon <= at!.index ? at!.index + at![0].length : undefined;
}

/**
 * Without the credentials of a parameter's address without its `//` (`?u=user:P@host/x`), encoded too: where a scheme
 * before them or a path or a port after the host says it is an address. `?q=a:b@c.d` may be anything: kept, and said
 * (`mayHoldPassword`), for an address changed by mistake is not read again. Each part is read once from its last `@`, not
 * to its end from every `=`: the address may be a stranger's, and as long as they like.
 */
function withoutBare(text: string): string {
  let out = '';
  let written = 0;
  for (const { from, to, any, address } of partsOf(text)) {
    Equals.lastIndex = from;
    for (let m = Equals.exec(text); m && m.index < to; m = Equals.exec(text)) {
      const start = Equals.lastIndex;
      const scheme = endOf(Scheme, text, start);
      let user = scheme ?? start;
      let end = scheme === undefined ? undefined : credentials(text, scheme, any);
      if (end === undefined) {
        user = start;
        end = credentials(text, start, address);
      }
      if (end === undefined) continue;
      out += text.slice(written, user);
      written = Equals.lastIndex = end;
    }
  }
  return written ? out + text.slice(written) : text;
}

/** Whether an address kept as it is (`withoutPassword`) has what may be a password all the same. */
export function mayHoldPassword(address: string): boolean {
  const text = withoutPassword(address);
  for (const { from, to, any } of partsOf(text)) {
    if (text[from - 1] === '/' && credentials(text, from, any) !== undefined) return true;
    Equals.lastIndex = from;
    for (let m = Equals.exec(text); m && m.index < to; m = Equals.exec(text))
      if (credentials(text, Equals.lastIndex, any) !== undefined) return true;
  }
  return false;
}

/** An address in a text: a quoted one whole, another up to what ends it there (a Markdown link's `)`). */
const Addresses = /"(?:https?|wss?|ftp):[^"\s]*"|(?:https?|wss?|ftp)(?::[\\/]+|%(?:25)*3A)[^\s"<>()]+/gi;

/** A text (a description, a JSON file) with every address in it by `withoutPassword`; the same text where none has one. */
export function withoutPasswordsIn(text: string): string {
  if (!/@|%(?:25)*40/.test(text)) return text;
  if (/^(?:https?|wss?|ftp):\S*$/i.test(text)) return withoutPassword(text);
  return text.replace(Addresses, (a) => (a[0] === '"' ? `"${withoutPassword(a.slice(1))}` : withoutPassword(a)));
}
