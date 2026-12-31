/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/** The exit codes. */
export const ExitCode = {
  Ok: 0,
  /** The page is not whole: something it needs is not in it, or it failed as it ran. */
  Page: 1,
  /** The command line is wrong. */
  Usage: 2,
  /** `check` found no browser: nothing is known of the page. */
  NoBrowser: 3,
  /** A file or an address could not be read or written. */
  Io: 4,
  /** A bug. */
  Internal: 5,
} as const;

/** What stops a step, said to who ran it; `next`: what to do about it. */
export class Failure extends Error {
  constructor(
    message: string,
    readonly code: (typeof ExitCode)[keyof typeof ExitCode] = ExitCode.Page,
    readonly next: readonly string[] = [],
  ) {
    super(message);
    this.name = 'Failure';
  }
}

export const messageOf = (e: unknown) => (e instanceof Error ? e.message : String(e));
