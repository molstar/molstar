/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The machine-wide lock of `check.ts`: a folder made by whoever holds it (`mkdir` is atomic), removed when done, so a
// shell script that takes the same folder by `mkdir` and frees it by `rmdir` shares it. The holder is written beside
// the folder (`<lock>.owner`: its process, the folder it means by inode and birth), never in it: `rmdir` removes an empty folder
// only. The folder's time is refreshed while it is held, so one judged by its age is not taken from a long run.
// Stale: the holder written for this very folder has ended; or no holder is written for it and it is over
// `UnownedStaleMs` old (a script's, ended without its cleanup).
import { mkdirSync, readFileSync, renameSync, rmdirSync, rmSync, statSync, utimesSync, writeFileSync } from "node:fs";
import { dirname } from "node:path";

export const UnownedStaleMs = 30 * 60_000;
const RefreshMs = 60_000;
/** A script that takes the lock again for its next command leaves it free for some 20 ms: a slower look never got it. */
const PollMs = 10;

/** The folder that stands there now, told from another at its path (an inode alone is used again). */
const folder = (lock: string): string | undefined => {
  try {
    const s = statSync(lock);
    return `${s.ino}:${s.birthtimeMs}`;
  } catch {
    return undefined;
  }
};

const alive = (pid: number): boolean => {
  try {
    process.kill(pid, 0);
    return true;
  } catch (e) {
    return (e as NodeJS.ErrnoException).code === "EPERM";
  }
};

/** Who holds the folder now: its process where it is written, and whether it is stale; undefined where it is free. */
export function holder(lock: string): { id: string; pid?: number; what?: string; stale: boolean } | undefined {
  const id = folder(lock);
  if (id === undefined) return undefined;
  try {
    const o = JSON.parse(readFileSync(`${lock}.owner`, "utf8")) as { pid: number; id: string; what: string };
    if (o.id === id) return { id, pid: o.pid, what: o.what, stale: !alive(o.pid) };
  } catch {
    // none written, or half written: judged by its age
  }
  const at = statSync(lock, { throwIfNoEntry: false })?.mtimeMs;
  return at === undefined ? undefined : { id, stale: Date.now() - at > UnownedStaleMs };
}

/** Removes the stale folder `id`: renamed first, and put back where another took it over in between. */
function clear(lock: string, id: string): void {
  const aside = `${lock}.${process.pid}`;
  try {
    renameSync(lock, aside);
    if (folder(aside) === id) rmSync(aside, { recursive: true });
    else renameSync(aside, lock);
  } catch {
    // another waiter was first
  }
}

/** Frees the lock where the process `pid`, ended, still holds it. */
export function freeOf(lock: string, pid: number): void {
  const h = holder(lock);
  if (h?.pid === pid) clear(lock, h.id);
}

/** Takes the lock, waiting while another holds it (`waiting` told once for each holder that wrote its name, once for all that did not); returns its release. */
export async function takeLock(
  lock: string,
  what: string,
  waiting: (holder: string) => void = () => {},
): Promise<() => void> {
  mkdirSync(dirname(lock), { recursive: true });
  let told: string | undefined;
  for (;;) {
    try {
      mkdirSync(lock);
      break;
    } catch (e) {
      if ((e as NodeJS.ErrnoException).code !== "EEXIST") throw e;
    }
    const h = holder(lock);
    if (h?.stale) clear(lock, h.id);
    else if (h) {
      const who = h.pid === undefined ? "a process that wrote no name" : `process ${h.pid}: ${h.what}`;
      if (told !== who) waiting(who);
      told = who;
      await new Promise((done) => setTimeout(done, PollMs));
    }
  }
  const mine = folder(lock);
  writeFileSync(`${lock}.owner`, JSON.stringify({ pid: process.pid, id: mine, what }));
  const refresh = setInterval(() => {
    if (folder(lock) === mine) utimesSync(lock, new Date(), new Date());
  }, RefreshMs);
  refresh.unref();
  let held = true;
  return () => {
    if (!held) return;
    held = false;
    clearInterval(refresh);
    if (folder(lock) !== mine) return;
    rmSync(`${lock}.owner`, { force: true });
    rmdirSync(lock);
  };
}
