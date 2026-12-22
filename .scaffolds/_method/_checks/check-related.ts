/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a change reaches, for `check.ts edit`: the packages it names, the files git says it touched, and the tests that
// import a touched file, nearest first. The graph is read from the sources' import lines, for the packages named alone
// (about a second): `vitest related` reads the whole workspace's first, 25 s before the first test of 2,800 files.
import { existsSync, readFileSync } from "node:fs";
import { basename, dirname, join, normalize } from "node:path";
import { git } from "../../principles/_checks/lib.ts";

export interface Package {
  dir: string;
  name: string;
  exports: Record<string, unknown>;
  /** The names it depends on, of every kind. */
  needs: string[];
}

export function readPackages(root: string, dirs: readonly string[]): Package[] {
  return dirs.map((dir) => {
    const m = JSON.parse(readFileSync(join(root, dir, "package.json"), "utf8")) as Record<string, object | undefined>;
    const needs = ["dependencies", "devDependencies", "peerDependencies"].flatMap((k) => Object.keys(m[k] ?? {}));
    return { dir, name: m.name as unknown as string, exports: (m.exports ?? {}) as Record<string, unknown>, needs };
  });
}

/** The packages and those that depend on them, through any number of steps. */
export function withDependents(all: readonly Package[], touched: readonly Package[]): Package[] {
  const out = new Set(touched);
  for (const p of out) for (const q of all) if (q.needs.includes(p.name)) out.add(q);
  return all.filter((p) => out.has(p));
}

/** What git says changed since `base`'s merge base (staged, unstaged, committed) and what it does not track yet. */
export function touchedFiles(root: string, base: string): string[] {
  const from = git(root, "merge-base", base, "HEAD").trim();
  const list = (...a: string[]) => git(root, ...a).split("\0").filter(Boolean);
  const changed = list("diff", "--name-only", "--no-renames", "-z", from);
  return [...new Set([...changed, ...list("ls-files", "--others", "--exclude-standard", "-z")])].sort();
}

/** The files the working tree holds under `dirs`, tracked or not. */
export function workingFiles(root: string, dirs: readonly string[]): string[] {
  const out = git(root, "ls-files", "--cached", "--others", "--exclude-standard", "-z", "--", ...dirs);
  return [...new Set(out.split("\0"))].filter((f) => f && existsSync(join(root, f)));
}

const Code = /\.(?:ts|tsx|mts|mjs|js)$/;
export const Test = /\.test\.(?:ts|tsx|mjs)$/;

/** What a source names: its imports (a type's alone is the type check's), and the files beside it it reads. */
export function namedBy(source: string): string[] {
  const out: string[] = [];
  for (const m of source.matchAll(/\b(?:import|export)\s+(?!type\b)[^'"`;]*?\bfrom\s*['"]([^'"\n]+)['"]/g)) out.push(m[1]!);
  for (const m of source.matchAll(/\bimport\s*\(?\s*['"]([^'"\n]+)['"]/g)) out.push(m[1]!);
  for (const m of source.matchAll(/\bnew URL\(\s*['"](\.[^'"\n]+)['"]/g)) out.push(m[1]!);
  return out;
}

/** The source an export names (`molstar-src`, else the export's own path). */
function exported(p: Package, sub: string): string | undefined {
  const source = (v: unknown): string | undefined =>
    typeof v === "string" ? v : v ? ((v as Record<string, string>)["molstar-src"] ?? undefined) : undefined;
  if (sub in p.exports) return source(p.exports[sub]);
  let best: { key: string; star: string } | undefined;
  for (const key of Object.keys(p.exports)) {
    const [head, tail] = key.split("*");
    if (tail === undefined || !sub.startsWith(head!) || !sub.endsWith(tail)) continue;
    if (!best || key.length > best.key.length) best = { key, star: sub.slice(head!.length, sub.length - tail.length) };
  }
  return best && source(p.exports[best.key])?.replace("*", best.star);
}

/** For each file, the files that name it. */
export function importersOf(root: string, packages: readonly Package[], files: readonly string[]): Map<string, string[]> {
  const known = new Set(files);
  const find = (path: string): string | undefined => {
    const bare = path.replace(/\.m?js$/, "");
    return [path, `${bare}.ts`, `${bare}.tsx`, `${path}.ts`, `${path}.tsx`, `${path}/index.ts`].find((f) => known.has(f));
  };
  const resolve = (from: string, spec: string): string | undefined => {
    if (spec.startsWith(".")) return find(normalize(join(dirname(from), spec)));
    const p = packages.find((q) => spec === q.name || spec.startsWith(`${q.name}/`));
    const path = p && exported(p, `.${spec.slice(p.name.length)}`);
    return path ? find(normalize(join(p.dir, path))) : undefined;
  };
  const out = new Map<string, string[]>();
  for (const f of files) {
    if (!Code.test(f)) continue;
    for (const spec of namedBy(readFileSync(join(root, f), "utf8"))) {
      const to = resolve(f, spec);
      if (to === undefined || to === f) continue;
      const list = out.get(to);
      if (list) list.push(f);
      else out.set(to, [f]);
    }
  }
  return out;
}

const stem = (f: string) => basename(f).split(".")[0]!;

/**
 * The tests that reach a touched file, nearest first: the touched tests (0), those named as a touched file is (1), then
 * by the imports between them.
 */
export function relatedTests(touched: readonly string[], importers: ReadonlyMap<string, readonly string[]>): { file: string; steps: number }[] {
  const steps = new Map(touched.map((f) => [f, 0]));
  for (const [f, n] of steps) for (const g of importers.get(f) ?? []) if (!steps.has(g)) steps.set(g, n + 1);
  const stems = new Set(touched.map(stem));
  return [...steps]
    .filter(([f]) => Test.test(f))
    .map(([file, n]) => ({ file, steps: n > 1 && stems.has(stem(file)) ? 1 : n }))
    .sort((a, b) => a.steps - b.steps || (a.file < b.file ? -1 : 1));
}

/**
 * The tests an edit runs: every touched one and every one a step away, then the nearest until `seconds` of tests over
 * `workers` are full, by the time each took last (`times`, ms).
 */
export function withinSeconds(tests: readonly { file: string; steps: number }[], times: Readonly<Record<string, number>>, seconds: number, workers: number): string[] {
  let room = seconds * 1000 * workers;
  return tests
    .filter((t) => {
      const cost = times[t.file] ?? 1000;
      if (t.steps > 1 && cost > room) return false;
      room -= cost;
      return true;
    })
    .map((t) => t.file);
}
