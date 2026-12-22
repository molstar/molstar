/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What `check.ts` started ends with it. A step's children may be groups of their own (a browser a test launches is), so
// a stop takes the whole tree by parent, not the group alone. A run also ends when whoever started it is gone, and a
// guard, a process of its own that waits on a pipe from the run, ends the trees and frees the lock where the run itself
// was killed and could not.
import { execFileSync, spawn } from "node:child_process";
import { freeOf } from "./check-lock.ts";

/** How often a run looks whether its parent is still there. */
const ParentMs = 1000;

/** The processes and all that descend from them, parents first. */
function treeOf(pids: readonly number[]): number[] {
  const children = new Map<number, number[]>();
  for (const l of execFileSync("ps", ["-axo", "pid=,ppid="], { encoding: "utf8" }).trim().split("\n")) {
    const [pid, parent] = l.trim().split(/\s+/).map(Number) as [number, number];
    children.set(parent, [...(children.get(parent) ?? []), pid]);
  }
  const out = [...pids];
  for (let i = 0; i < out.length; i++) out.push(...(children.get(out[i]!) ?? []));
  return out;
}

/** Ends each step's process, its group and its descendants. */
export function endTrees(pids: readonly number[]): void {
  if (!pids.length) return;
  for (const pid of [...treeOf(pids), ...pids.map((p) => -p)]) {
    try {
      process.kill(pid, "SIGKILL");
    } catch {
      // ended already
    }
  }
}

export interface Children {
  add(pid: number): void;
  delete(pid: number): void;
  end(): void;
}

/** The steps' processes, guarded; `orphaned` is called once the process that started this one is gone. */
export function guarded(lock: string | undefined, orphaned: () => void): Children {
  const pids = new Set<number>();
  const guard = spawn(process.execPath, [import.meta.filename, "--guard", String(process.pid), ...(lock ? [lock] : [])], { stdio: ["pipe", "ignore", "ignore"], detached: true });
  guard.unref();
  (guard.stdin as unknown as { unref(): void }).unref();
  guard.stdin.on("error", () => {});
  const tell = () => guard.stdin.write(`${JSON.stringify([...pids])}\n`);
  const parent = process.ppid;
  const look = setInterval(() => {
    if (process.ppid === parent) return;
    clearInterval(look);
    orphaned();
  }, ParentMs);
  look.unref();
  return {
    add: (pid) => void (pids.add(pid), tell()),
    delete: (pid) => void (pids.delete(pid), tell()),
    end: () => endTrees([...pids]),
  };
}

if (import.meta.main && process.argv[2] === "--guard") {
  let text = "";
  process.stdin.setEncoding("utf8");
  process.stdin.on("data", (d) => {
    text = (text + d).split("\n").slice(-2).join("\n");
  });
  process.stdin.once("close", () => {
    const last = text.split("\n")[0];
    endTrees(last ? (JSON.parse(last) as number[]) : []);
    if (process.argv[4]) freeOf(process.argv[4], Number(process.argv[3]));
  });
}
