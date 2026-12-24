/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Whether a change is good, by one command (`loop.md`, Checks): `edit` while a file is changed, `merge` on each merged
// tree, `close` at a gate and the close. It prints one line a check (its name, ok or failed, its seconds), a failed
// one's output below it, and exits 1 when any failed.
// - `edit`: from git (committed since the base, staged, unstaged, untracked), the touched packages' quick tests that
//   import what changed, nearest first and as many as fit `editSeconds` (the rest are the merge's), the project's
//   types, the types of the tests of the touched packages and of those named that depend on them, and the scaffold's
//   checks where a file of `.scaffolds/` changed.
// - `merge`: the packages' quick and medium tests, their consumers' quick ones, the project's types and the tests',
//   lint, format, the workspace's check, the scaffold's checks, then what the instance adds.
// - `close`: merge, then the heavy lane alone: its bounds are times.
// What is independent runs side by side within `slots` (a check takes one, the tests one a worker); `after` waits for a
// check to pass, `alone` for every other to end. The whole run holds the machine's lock (`check-lock.ts`), so two runs
// of two worktrees are never timed or starved by each other. A check's log is kept in `.cache/check/`.
// Nothing runs without an end: a check has its minutes, a test file its own, the whole run its mode's (`Limits`); past
// one it is stopped with all it started and fails, the test files it was in named. A run stopped, killed or left by the
// process that started it takes its children down and frees the lock (`check-children.ts`).
// The instance's part is `<instance>/_checks/check.json`, required: `packages` (their folders) and `base` (the branch an
// edit is read against; a pattern takes its highest version); optionally
// - `consumers`: folders of packages built on these, whose quick tests and types a merge runs too;
// - `workers` (4), `slots` (8), `editSeconds` (15), `minutes` (a mode's limit, where `Limits` is too short);
// - `scaffold`: `paths` (what `paths-check` reads, a pattern; default the scaffold and its packages), `allow` (patterns
//   of files `principles-ids` leaves unread: source material quoted as it is, whose section signs are not our ids) and
//   `steps` (the scaffold's own checks, commands as arrays);
// - `merge`: more checks (`name`, `steps`: commands as arrays, run in order; `after`, `slots`, `alone`, `minutes`).
// A step prints `note: …` for what passes and should still be said (something skipped).
// Usage: check.ts [root] --instance .scaffolds/<name> <edit|merge|close> [--base <ref>] [--lock <dir>|none]
//          [--only <name,name>] | --self-check
//   --lock        the lock's folder; default `CHECK_LOCK`, else `.cache/heavy.lock` of the main checkout; `none` where
//                 the caller holds it
//   --only        these checks alone, the mode's or the merge's
//   --self-check  planted checks, locks and packages, each judged as it should be (no instance's packages run)
import { execFileSync, spawn, spawnSync } from "node:child_process";
import { closeSync, existsSync, mkdirSync, mkdtempSync, openSync, readdirSync, readFileSync, rmSync, utimesSync, writeFileSync } from "node:fs";
import { tmpdir } from "node:os";
import { delimiter, dirname, join, relative, resolve } from "node:path";
import { git } from "../../principles/_checks/lib.ts";
import { type Children, endTrees, guarded } from "./check-children.ts";
import { holder, takeLock, UnownedStaleMs } from "./check-lock.ts";
import { importersOf, type Package, readPackages, relatedTests, Test, touchedFiles, withDependents, withinSeconds, workingFiles } from "./check-related.ts";
import { closedHistory, finish, instanceFile, methodArgs, trackedFiles, usage } from "./lib.ts";

interface Check {
  name: string;
  steps: string[][];
  /** Its steps do not build on each other: all run, and all that fail are said. */
  each?: boolean;
  /** Said after its line: what it ran on. */
  about?: string;
  after?: string[];
  slots?: number;
  alone?: boolean;
  /** After these it is stopped and failed. Default 5. */
  minutes?: number;
  /** A test run's: the file its reporter keeps the test files under way in, and the minutes each may take. */
  files?: { running: string; minutes: number };
  env?: Record<string, string>;
}
interface Instance {
  packages: string[];
  consumers?: string[];
  base: string;
  workers?: number;
  slots?: number;
  editSeconds?: number;
  minutes?: Partial<Record<Mode, number>>;
  scaffold?: { paths?: string; allow?: string[]; steps?: string[][] };
  merge?: Check[];
}
interface Outcome {
  name: string;
  state: "ok" | "failed" | "not run";
  seconds: number;
  /** When it ran, in ms since the first began (the self-check's). */
  from: number;
  to: number;
}

const Modes = ["edit", "merge", "close"] as const;
type Mode = (typeof Modes)[number];
const TailLines = 80;
/** The minutes a whole run may take, the wait for the lock aside, and one test file of a lane. */
const Limits = { edit: 3, merge: 8, close: 75 } as const;
const FileMinutes = { quick: 1, pr: 2, heavy: 35 } as const;
const CheckMinutes = 5;

let children: Children;

/** The test files under way and since when; none where the run is no test run or has not begun. */
function underWay(root: string, c: Check): [string, number][] {
  try {
    return Object.entries(JSON.parse(readFileSync(join(root, c.files!.running), "utf8")) as Record<string, number>).map(([f, at]) => [relative(root, f), at]);
  } catch {
    return [];
  }
}

/** Runs one check's steps in order, their output in its log; the step that failed, if any. `end`: when the run must. */
async function runCheck(root: string, logs: string, c: Check, end: number): Promise<{ failed?: string; log: string }> {
  const log = join(logs, `${c.name.replace(/[^\w-]+/g, "-")}.log`);
  const out = openSync(log, "w");
  const minutes = c.minutes ?? CheckMinutes;
  const from = Date.now();
  if (c.files) rmSync(join(root, c.files.running), { force: true });
  /** Why it is stopped now, if it is. */
  const over = (): string | undefined => {
    const now = Date.now();
    const files = c.files ? underWay(root, c) : [];
    const long = files.filter(([, at]) => now - at > c.files!.minutes * 60_000).map(([f]) => f);
    if (long.length) return `stopped: over ${c.files!.minutes} min in ${long.join(", ")}`;
    const why = now - from > minutes * 60_000 ? `stopped after ${minutes} min` : now > end ? "stopped: the whole run is over its time" : undefined;
    return why && `${why}${files.length ? `, in ${files.map(([f]) => f).join(", ")}` : ""}`;
  };
  const bad: string[] = [];
  try {
    for (const argv of c.steps) {
      const words = argv.join(" ").slice(0, 200);
      const child = spawn(argv[0]!, argv.slice(1), { cwd: root, env: { ...process.env, FORCE_COLOR: "0", NO_COLOR: "1", ...c.env }, stdio: ["ignore", out, out], detached: true });
      const pid = child.pid;
      if (pid) children.add(pid);
      const failed = await new Promise<string | undefined>((done) => {
        const look = setInterval(() => {
          const why = over();
          if (!why) return;
          clearInterval(look);
          done(`${why}: ${words}`);
          if (pid) endTrees([pid]);
        }, 250);
        const ended = (why: string | undefined) => {
          clearInterval(look);
          if (pid) children.delete(pid);
          done(why);
        };
        child.once("error", (e) => ended(`${words}: ${e.message}`));
        child.once("close", (code, signal) => ended(code === 0 ? undefined : `${words}: exit ${signal ?? code}`));
      });
      if (!failed) continue;
      bad.push(failed);
      if (!c.each || failed.startsWith("stopped")) break;
    }
    return bad.length ? { failed: bad.join("\n    "), log } : { log };
  } finally {
    closeSync(out);
  }
}

/** Runs the checks side by side within `slots`, each told as it ends. */
async function runAll(root: string, checks: readonly Check[], slots: number, logs: string, say: (line: string) => void, minutes: number): Promise<Outcome[]> {
  mkdirSync(logs, { recursive: true });
  const width = Math.max(...checks.map((c) => c.name.length));
  const line = (name: string, state: string, seconds: number, about?: string) =>
    say(`${name.padEnd(width)}  ${state.padEnd(7)} ${seconds.toFixed(0).padStart(4)} s${about ? `  ${about}` : ""}`);
  const start = Date.now();
  const outcomes: Outcome[] = [];
  const ended = new Map<string, Outcome["state"]>();
  const waiting = [...checks];
  const going = new Map<Check, Promise<void>>();
  let used = 0;
  let alone = false;
  const cost = (c: Check) => Math.min(slots, c.slots ?? 1);
  while (waiting.length || going.size) {
    for (const c of [...waiting]) {
      const before = (c.after ?? []).filter((n) => checks.some((d) => d.name === n));
      const broken = before.find((n) => ended.has(n) && ended.get(n) !== "ok");
      if (broken) {
        waiting.splice(waiting.indexOf(c), 1);
        ended.set(c.name, "not run");
        outcomes.push({ name: c.name, state: "not run", seconds: 0, from: 0, to: 0 });
        line(c.name, "not run", 0, `after ${broken}`);
        continue;
      }
      if (alone || before.some((n) => !ended.has(n))) continue;
      if (c.alone ? going.size > 0 || waiting.some((d) => !d.alone) : used + cost(c) > slots) continue;
      waiting.splice(waiting.indexOf(c), 1);
      used += cost(c);
      alone = c.alone ?? false;
      const from = Date.now() - start;
      going.set(
        c,
        runCheck(root, logs, c, start + minutes * 60_000).then(({ failed, log }) => {
          const to = Date.now() - start;
          const state = failed ? "failed" : "ok";
          ended.set(c.name, state);
          outcomes.push({ name: c.name, state, seconds: (to - from) / 1000, from, to });
          line(c.name, state, (to - from) / 1000, c.about);
          const text = readFileSync(log, "utf8").trimEnd().split("\n");
          if (failed) {
            if (text.length > TailLines) say(`    … ${text.length - TailLines} lines before, in ${relative(root, log)}`);
            for (const l of text.slice(-TailLines)) say(`    ${l}`);
            say(`    ${failed}`);
          } else for (const l of text) if (l.startsWith("note: ")) say(`    ${l}`);
          used -= cost(c);
          if (c.alone) alone = false;
          going.delete(c);
        }),
      );
    }
    if (going.size) await Promise.race(going.values());
  }
  return outcomes;
}

/** The base's branch: as given, or the highest version a pattern names. */
function baseOf(root: string, pattern: string): string {
  if (!pattern.includes("*")) return pattern;
  const [first] = git(root, "for-each-ref", "--sort=-version:refname", "--count=1", "--format=%(refname:short)", `refs/heads/${pattern}`).split("\n");
  if (!first) usage(`no branch is named ${pattern}: give --base <ref>`);
  return first;
}

/** The type checks of packages the root's `tsc -b` leaves out: every `tsconfig*.json` that is not one of its projects. */
function typesOf(root: string, dirs: readonly string[]): string[][] {
  const text = readFileSync(join(root, "tsconfig.json"), "utf8");
  const built = new Set([...text.matchAll(/"path"\s*:\s*"([^"]+)"/g)].map((m) => resolve(root, m[1]!)));
  return dirs.flatMap((dir) =>
    readdirSync(join(root, dir))
      .filter((f) => /^tsconfig.*\.json$/.test(f) && !(f === "tsconfig.json" && built.has(resolve(root, dir))))
      .map((f) => [bin("tsc"), "-p", `${dir}/${f}`, "--noEmit"]),
  );
}

const bin = (name: string) => join("node_modules", ".bin", name);
const LogDir = join(".cache", "check");

/** One Vitest run of a lane over files or folders, its times read back by `keepTimes`. */
function tests(root: string, name: string, lane: keyof typeof FileMinutes, over: readonly string[], workers: number, minutes: number): Check {
  // the medium lane's native backends, installed apart where they are (`pnpm native:install`)
  const native = join(root, ".cache", "native", "node_modules");
  const path = [...(existsSync(native) ? [native] : []), ...(process.env.NODE_PATH ? [process.env.NODE_PATH] : [])];
  const running = join(LogDir, `${lane}.running.json`);
  return {
    name,
    steps: [
      [bin("vitest"), "run", "--mode", lane, `--maxWorkers=${workers}`, "--passWithNoTests", "--silent=passed-only", "--reporter=default", "--reporter=json", `--reporter=${join(import.meta.dirname, "check-running.ts")}`, `--outputFile.json=${join(LogDir, `${lane}.json`)}`, ...over],
    ],
    slots: workers,
    minutes,
    files: { running, minutes: FileMinutes[lane] },
    env: { CHECK_RUNNING: join(root, running), ...(path.length ? { NODE_PATH: path.join(delimiter) } : {}) },
  };
}

/** How long each test file took last (ms), kept beside the logs: what an edit fits into its seconds. */
function keepTimes(root: string, lanes: readonly string[]): void {
  const times = readTimes(root);
  for (const lane of lanes) {
    const path = join(root, LogDir, `${lane}.json`);
    if (!existsSync(path)) continue;
    const run = JSON.parse(readFileSync(path, "utf8")) as { testResults: { name: string; startTime: number; endTime: number; assertionResults: unknown[] }[] };
    for (const t of run.testResults) if (t.assertionResults.length) times[relative(root, t.name)] = Math.round(t.endTime - t.startTime);
    rmSync(path);
  }
  writeFileSync(join(root, LogDir, "times.json"), JSON.stringify(times));
}
function readTimes(root: string): Record<string, number> {
  const path = join(root, LogDir, "times.json");
  return existsSync(path) ? (JSON.parse(readFileSync(path, "utf8")) as Record<string, number>) : {};
}

const minutesOf = (set: Instance, mode: Mode): number => set.minutes?.[mode] ?? Limits[mode];

/** What the principles package and the method check in a scaffold, those that need the instance's file where it has it. */
function scaffoldCheck(root: string, instance: string, set: Instance): Check {
  const package_ = ".scaffolds/principles";
  const name = instance.replace(/^\.scaffolds\//, "");
  const has = (file: string) => existsSync(join(root, instance, "_checks", file));
  const method = (check: string, ...a: string[]) => ["node", `.scaffolds/_method/_checks/${check}.ts`, ...a];
  // records and closed work folders are never edited: what is found there could not be put right
  const history = closedHistory(root, trackedFiles(root)).filter((d) => d.startsWith(`${instance}/`));
  const left = history.length ? ["--allow", `^(${history.map((d) => d.replaceAll(".", "\\.")).join("|")})`] : [];
  const paths = set.scaffold?.paths ?? `^(${[instance, ...set.packages].map((d) => d.replaceAll(".", "\\.")).join("|")})/`;
  return {
    name: "scaffold",
    each: true,
    ...(history.length ? { about: `ids and paths not read in ${history.length} closed work folders and records` } : {}),
    steps: [
      ["node", `${package_}/_checks/principles-ids.ts`, "--package", package_, "--instance", instance, "--allow", `^(?!\\.scaffolds/(principles|_method|${name})/)`, ...left, ...(set.scaffold?.allow ?? []).flatMap((a) => ["--allow", a])],
      ["node", `${package_}/_checks/paths-check.ts`, "--allow", `^(?!${paths.replace(/^\^/, "")})`, ...left],
      ["node", `${package_}/_checks/merge-gate.ts`, "--package", package_, "--instance", instance],
      method("closed-work", "--instance", instance),
      ...["defaults-designed", "designs-in-specs", "no-design-citations", "file-size", "recipes-run"].filter((c) => has(`${c}.json`)).map((c) => method(c, "--instance", instance)),
      method("links"),
      method("rule-budget"),
      ...(set.scaffold?.steps ?? []),
    ],
  };
}

/** The edit's checks, and what is said before them. */
function editChecks(root: string, instance: string, set: Instance, base: string): { checks: Check[]; said: string[] } {
  const all = readPackages(root, [...set.packages, ...(set.consumers ?? [])]);
  const files = touchedFiles(root, base);
  const of = (p: Package) => files.filter((f) => f.startsWith(`${p.dir}/`));
  const touched = all.filter((p) => of(p).length);
  const inside = touched.flatMap(of);
  const said = [inside.length ? `${inside.length} files touched since ${base}: ${touched.map((p) => p.name).join(", ")}` : `no package of this scaffold touched since ${base}`];
  const outside = files.filter((f) => !inside.includes(f) && !f.startsWith("."));
  if (outside.length) said.push(`not checked here, in no package named: ${outside.slice(0, 4).join(", ")}${outside.length > 4 ? ` and ${outside.length - 4} more` : ""}`);
  const scaffold = files.some((f) => f.startsWith(".scaffolds/")) ? [scaffoldCheck(root, instance, set)] : [];
  if (!touched.length) return { checks: scaffold, said };
  const own = workingFiles(root, touched.map((p) => p.dir));
  const related = relatedTests(inside, importersOf(root, all, own)).filter((t) => own.includes(t.file));
  // what no import names decides more than one test (a manifest, a configuration): the package's own
  const whole = touched.filter((p) => of(p).some((f) => /\.json$/.test(f) && !related.some((t) => t.steps > 0)));
  for (const p of whole) for (const file of own) if (file.startsWith(`${p.dir}/`) && Test.test(file) && !related.some((t) => t.file === file)) related.push({ file, steps: 99 });
  // a file of a slower lane runs none of its tests in the quick one
  const slow = (f: string) => /^\s*(?:\/\/|\/?\*+)\s*@module-tag\s+(?:medium|heavy)\b/m.test(readFileSync(join(root, f), "utf8"));
  const quick = related.filter((t) => !slow(t.file));
  const slower = related.filter((t) => t.steps === 0 && !quick.includes(t)).map((t) => t.file);
  if (slower.length) said.push(`touched, and of a slower lane, not run here: ${slower.join(", ")}`);
  const workers = set.workers ?? 4;
  const picked = withinSeconds(quick, readTimes(root), set.editSeconds ?? 15, workers);
  const rest = quick.length - picked.length;
  const checks: Check[] = [];
  if (picked.length) checks.push({ ...tests(root, "tests", "quick", picked, workers, minutesOf(set, "edit")), about: rest ? `the ${picked.length} nearest files of ${quick.length}; the rest at the merge` : `${picked.length} files` });
  else said.push("no quick test of these packages imports what changed");
  const reach = withDependents(all, touched).map((p) => p.dir);
  checks.push(...types(root, reach), ...scaffold);
  return { checks, said };
}

/** The project's types, and those of the packages' tests and stories where they have projects of their own. */
function types(root: string, dirs: readonly string[]): Check[] {
  const steps = typesOf(root, dirs);
  return [{ name: "tsc -b", steps: [[bin("tsc"), "-b"]] }, ...(steps.length ? [{ name: "types", steps, each: true, about: "the tests' and stories'" }] : [])];
}

function mergeChecks(root: string, instance: string, set: Instance, mode: Mode): Check[] {
  const over = set.packages.map((d) => `${d}/`);
  const consumers = set.consumers ?? [];
  const minutes = minutesOf(set, mode);
  const workers = set.workers ?? 4;
  const checks: Check[] = [
    { ...tests(root, "tests", "pr", over, workers, minutes), about: "quick and medium" },
    ...(consumers.length ? [{ ...tests(root, "consumers", "quick", consumers.map((d) => `${d}/`), workers, minutes), about: "the quick tests of what is built on them" }] : []),
    ...types(root, [...set.packages, ...consumers]),
    scaffoldCheck(root, instance, set),
    ...(set.merge ?? []),
    { name: "lint", steps: [["pnpm", "lint"]] },
    { name: "format", steps: [["pnpm", "format:check"]] },
    { name: "workspace", steps: [["pnpm", "check:workspace"]], after: ["tsc -b"] },
  ];
  if (mode === "close") checks.push({ ...tests(root, "heavy", "heavy", over, 2, minutes), after: ["tsc -b"], alone: true });
  return checks;
}

/** The files the index holds otherwise than the working tree, said: a check that reads the index misses them. */
function unstaged(root: string): string | undefined {
  const files = git(root, "status", "--porcelain", "-z", "--no-renames", "--untracked-files=all").split("\0").filter((l) => l && l[1] !== " ").map((l) => l.slice(3));
  if (!files.length) return undefined;
  return `not staged: ${files.slice(0, 4).join(", ")}${files.length > 4 ? ` and ${files.length - 4} more` : ""}; the checks that read the git index miss what is new`;
}

async function main(): Promise<void> {
  const mode = process.argv.slice(2).find((a): a is Mode => (Modes as readonly string[]).includes(a));
  if (mode) process.argv.splice(process.argv.indexOf(mode), 1);
  const { root, instance, flags, values } = methodArgs({ flags: ["--self-check"], values: ["--base", "--lock", "--only"] });
  if (flags.has("--self-check")) return selfCheck();
  if (!mode) usage(`check.ts --instance .scaffolds/<name> <${Modes.join("|")}>`);
  const set = instanceFile<Instance>(root, instance, "check.json");
  const say = (l: string) => console.log(l);
  const start = Date.now();
  let checks: Check[];
  if (mode === "edit") {
    const e = editChecks(root, instance, set, values.get("--base") ?? baseOf(root, set.base));
    for (const l of e.said) say(l);
    checks = e.checks;
  } else checks = mergeChecks(root, instance, set, mode);
  const only = values.get("--only")?.split(",");
  if (only) {
    const known = mode === "edit" ? [...checks, ...mergeChecks(root, instance, set, "merge").filter((c) => !checks.some((d) => d.name === c.name))] : checks;
    for (const n of only) if (!known.some((c) => c.name === n)) usage(`--only ${n}: there is ${known.map((c) => c.name).join(", ")}`);
    checks = known.filter((c) => only.includes(c.name));
  }
  if (checks.some((c) => c.name === "scaffold")) {
    const note = unstaged(root);
    if (note) say(note);
  }
  if (!checks.length) return void say(`check ${mode}: ok, nothing to run`);

  const shared = resolve(root, git(root, "rev-parse", "--git-common-dir").trim());
  const lock = values.get("--lock") ?? process.env.CHECK_LOCK ?? join(dirname(shared), ".cache", "heavy.lock");
  const at = lock === "none" ? undefined : resolve(root, lock);
  let free = () => {};
  const quit = () => {
    children.end();
    free();
    process.exit(130);
  };
  children = guarded(at, quit);
  for (const signal of ["SIGINT", "SIGTERM", "SIGHUP"] as const) process.once(signal, quit);
  if (at) free = await takeLock(at, `check ${mode} in ${root}`, (who) => say(`waiting for the machine's lock, held by ${who}`));
  const waited = Date.now() - start;
  try {
    const outcomes = await runAll(root, checks, set.slots ?? 8, join(root, LogDir), say, minutesOf(set, mode));
    keepTimes(root, ["quick", "pr"]);
    const bad = outcomes.filter((o) => o.state !== "ok").map((o) => o.name);
    const seconds = ((Date.now() - start - waited) / 1000).toFixed(0);
    say(`check ${mode}: ${bad.length ? `failed: ${bad.join(", ")}` : `ok, ${outcomes.length} checks`}, ${seconds} s${waited > 5000 ? ` after ${(waited / 1000).toFixed(0)} s for the lock` : ""}`);
    process.exitCode = bad.length ? 1 : 0;
  } finally {
    free();
  }
}

/** Planted cases, each judged as it should be. */
async function selfCheck(): Promise<void> {
  const wrong: string[] = [];
  let count = 0;
  const expect = (what: string, got: unknown, want: unknown) => {
    count++;
    if (JSON.stringify(got) !== JSON.stringify(want)) wrong.push(`${what}: ${JSON.stringify(got)}, expected ${JSON.stringify(want)}`);
  };
  const dir = mkdtempSync(join(tmpdir(), "check-"));
  const node = (code: string) => [process.execPath, "-e", code];
  const nap = "setTimeout(() => {}, 250)";
  children = guarded(undefined, () => process.exit(1));
  try {
    // the runner: what fails, what waits for it, what is said, how many at once, what runs alone, what never ends
    const lines: string[] = [];
    const planted: Check[] = [
      { name: "good", steps: [node(`console.log("quiet"); console.log("note: skipped one"); ${nap}`)] },
      { name: "wide", steps: [node(nap)], slots: 2 },
      { name: "bad", steps: [node(""), node("console.log('the reason'); process.exit(3)"), node("console.log('never')")] },
      { name: "each", steps: [node("process.exit(4)"), node("console.log('all said'); process.exit(5)")], each: true },
      { name: "after bad", steps: [node("")], after: ["bad"] },
      { name: "after good", steps: [node("")], after: ["good"] },
      { name: "hung", steps: [node("setInterval(() => {}, 1000)")], minutes: 0.5 / 60 },
      { name: "timed", steps: [node(nap)], alone: true },
      { name: "absent", steps: [["no-such-command"]] },
    ];
    const out = await runAll(dir, planted, 2, join(dir, "logs"), (l) => lines.push(l), 1);
    const state = (n: string) => out.find((o) => o.name === n)?.state;
    expect("each check's end", planted.map((c) => state(c.name)), ["ok", "ok", "failed", "failed", "not run", "ok", "failed", "ok", "failed"]);
    const said = lines.join("\n");
    expect("said: a failure's output and step, a note; not said: what passed, what did not run", ["the reason", "exit 3", "exit 4", "all said", "exit 5", "note: skipped one", "after bad", "stopped after", "quiet", "never"].map((w) => said.includes(w)), [true, true, true, true, true, true, true, true, false, false]);
    const at = (n: string) => out.find((o) => o.name === n)!;
    const beside = (a: Outcome, b: Outcome) => a.name !== b.name && a.from < b.to && b.from < a.to;
    expect("two slots taken: nothing beside", out.filter((o) => o.state !== "not run" && beside(o, at("wide"))).map((o) => o.name), []);
    expect("alone: nothing beside", out.filter((o) => o.state !== "not run" && beside(o, at("timed"))).map((o) => o.name), []);

    // a test file over its own time, the run over its: named
    const under = (c: Partial<Check>) => ({ name: "t", steps: [node(`require("fs").writeFileSync("r.json", JSON.stringify({ [process.cwd() + "/a.test.ts"]: Date.now() })); setInterval(() => {}, 1000)`)], ...c });
    const ends: string[] = [];
    await runAll(dir, [under({ files: { running: "r.json", minutes: 0.5 / 60 } })], 1, join(dir, "logs"), (l) => ends.push(l), 1);
    await runAll(dir, [under({ files: { running: "r.json", minutes: 1 } })], 1, join(dir, "logs"), (l) => ends.push(l), 1 / 60);
    expect("a test file that hangs is named", [/over [\d.]+ min in .*a\.test\.ts/, /whole run is over its time, in .*a\.test\.ts/].map((w) => w.test(ends.join("\n"))), [true, true]);

    // a run stopped, killed, or left by its parent: what it started ends, a group of its own too, and the lock is free
    const alive = (pid: number) => {
      try {
        process.kill(pid, 0);
        return true;
      } catch {
        return false;
      }
    };
    const held = join(dir, "held");
    const here = (f: string) => JSON.stringify(join(import.meta.dirname, f));
    const browser = `require("child_process").spawn(process.execPath, ["-e", "setInterval(() => {}, 1000)"], { detached: true, stdio: "ignore" })`;
    const step = `const b = ${browser}; console.log(b.pid); setInterval(() => {}, 1000)`;
    writeFileSync(join(dir, "run.mjs"), `import { spawn } from "node:child_process"; import { guarded } from ${here("check-children.ts")}; import { takeLock } from ${here("check-lock.ts")};
      let free = () => {}; const quit = () => { c.end(); free(); process.exit(130); }; const c = guarded(${JSON.stringify(held)}, quit); process.once("SIGTERM", quit);
      free = await takeLock(${JSON.stringify(held)}, "planted");
      const s = spawn(process.execPath, ["-e", ${JSON.stringify(step)}], { detached: true, stdio: ["ignore", "pipe", "ignore"] }); c.add(s.pid);
      s.stdout.once("data", (d) => console.log(process.pid, s.pid, Number(d))); setInterval(() => {}, 1000);`);
    for (const how of ["SIGTERM", "SIGKILL", "its parent gone"]) {
      const parent = spawn(process.execPath, ["-e", `require("child_process").spawn(process.execPath, [${JSON.stringify(join(dir, "run.mjs"))}], { stdio: "inherit" }); setInterval(() => {}, 1000)`], { stdio: ["ignore", "pipe", "inherit"] });
      const pids = String(await new Promise((d) => parent.stdout.once("data", d))).trim().split(" ").map(Number);
      if (how.startsWith("SIG")) process.kill(pids[0]!, how as NodeJS.Signals);
      else parent.kill("SIGKILL");
      const until = Date.now() + 5000;
      while (Date.now() < until && (pids.some(alive) || existsSync(held))) await new Promise((d) => setTimeout(d, 50));
      expect(`${how}: the run, its step and the step's own group end, the lock is free`, [...pids.map(alive), existsSync(held)], [false, false, false, false]);
      parent.kill("SIGKILL");
      endTrees(pids.filter(alive));
    }

    // the lock: one holder at a time; a holder gone, or an old folder with none written, taken over; a live one waited for
    const lock = join(dir, "lock");
    const order: string[] = [];
    const use = async (n: string) => {
      const free = await takeLock(lock, n);
      order.push(`${n} in`);
      await new Promise((d) => setTimeout(d, 60));
      order.push(`${n} out`);
      free();
    };
    await Promise.all([use("a"), use("b")]);
    expect("one holder at a time", order.map((o) => o.split(" ")[1]), ["in", "out", "in", "out"]);
    expect("freed: folder and holder gone", readdirSync(dir).filter((f) => f.startsWith("lock")), []);
    const crashed = spawn(process.execPath, ["--input-type=module", "-e", `import { takeLock } from ${JSON.stringify(join(import.meta.dirname, "check-lock.ts"))}; await takeLock(${JSON.stringify(lock)}, "crashed"); process.kill(process.pid, "SIGKILL")`]);
    await new Promise((d) => crashed.once("exit", d));
    expect("a holder gone is stale", holder(lock)?.stale, true);
    await use("c");
    mkdirSync(lock);
    expect("a folder with no holder written stands", holder(lock)?.stale, false);
    const old = new Date(Date.now() - UnownedStaleMs - 1000);
    utimesSync(lock, old, old);
    expect("an old one is stale", holder(lock)?.stale, true);
    await use("d");
    expect("taken over", order.slice(4), ["c in", "c out", "d in", "d out"]);

    // the scaffold's checks: those whose file the instance has, its own last
    const own = join(dir, "own");
    const plant = (f: string, text: string) => {
      mkdirSync(dirname(join(own, f)), { recursive: true });
      writeFileSync(join(own, f), text);
    };
    const machine = `see ${["", "home", "t", "x.md"].join("/")}\n`;
    plant(".scaffolds/x/_checks/file-size.json", "{}");
    plant(".scaffolds/x/_checks/closed-work.json", '{ "exempt": ["w3"] }');
    plant(".scaffolds/x/design/a.md", machine);
    plant(".scaffolds/x/records/README.md", machine);
    plant(".scaffolds/x/records/w1/r.md", machine);
    for (const [work, state] of [["w1", "Done.\n\nClosed 2026-01-01: r.md,\nwrapped.\n"], ["w3", "Ended before the rule.\n"], ["w2", "Closed is not said last.\n\nNext: A.\n"]]) {
      plant(`.scaffolds/x/execution/${work}/state.md`, state!);
      plant(`.scaffolds/x/execution/${work}/plan.md`, machine);
    }
    execFileSync("git", ["init", "-q"], { cwd: own });
    execFileSync("git", ["add", "."], { cwd: own });
    const scaffold = scaffoldCheck(own, ".scaffolds/x", { packages: ["packages/x"], base: "main", scaffold: { allow: ["^quoted/"], steps: [["node", "own.ts"]] } }).steps;
    expect("the scaffold's checks", scaffold.map((s) => s[1]!.replace(/^.*\/|\.ts$/g, "")), ["principles-ids", "paths-check", "merge-gate", "closed-work", "file-size", "links", "rule-budget", "own"]);
    expect("what is quoted, left unread by the ids", scaffold[0]!.slice(-2), ["--allow", "^quoted/"]);
    const skipped = new RegExp(scaffold[1]![3]!);
    expect("paths read: the scaffold and its packages alone", [".scaffolds/x/a.md", "packages/x/a.ts", "packages/xy/a.ts", ".scaffolds/y/a.md"].map((f) => !skipped.test(f)), [true, true, false, false]);
    const read = spawnSync("node", [join(import.meta.dirname, "../../principles/_checks/paths-check.ts"), own, ...scaffold[1]!.slice(2)], { encoding: "utf8" });
    expect("a path of one machine fails where it can be edited, not in a record or a closed folder", [read.status, [...read.stderr.matchAll(/- (\S+):\d/g)].map((m) => m[1])], [1, ["design/a.md", "execution/w2/plan.md", "records/README.md"].map((f) => `.scaffolds/x/${f}`)]);

    // git and the graph: two packages, a file of each sort changed
    const repo = join(dir, "repo");
    const write = (f: string, text: string) => {
      mkdirSync(dirname(join(repo, f)), { recursive: true });
      writeFileSync(join(repo, f), text);
    };
    const run = (...a: string[]) => execFileSync("git", ["-c", "user.name=t", "-c", "user.email=t@t", ...a], { cwd: repo, stdio: "pipe" });
    write("a/package.json", JSON.stringify({ name: "@t/a", exports: { ".": { "molstar-src": "./src/index.ts" }, "./*": { "molstar-src": "./src/*.ts" } } }));
    write("b/package.json", JSON.stringify({ name: "@t/b", dependencies: { "@t/a": "*" } }));
    write("a/src/index.ts", "export { x } from './x.js';\n");
    write("a/src/x.ts", "export const x = 1;\n");
    write("a/src/y.ts", "export const y = 1;\nexport interface Y {}\n");
    write("a/_spec/x.md", "x\n");
    write("a/_test/x.test.ts", "import { x } from '../src/index.js';\n");
    write("a/_test/far.test.ts", "import {\n  x,\n} from '@t/a';\n");
    write("a/_test/y.test.ts", "import type { Y } from '../src/y.js';\nconst spec = new URL('../_spec/x.md', import.meta.url);\n");
    write("b/_test/b.test.ts", "const a = await import('@t/a/x');\n");
    run("init", "-q", "-b", "line-9");
    run("add", ".");
    run("commit", "-qm", "base");
    run("branch", "line-10");
    run("checkout", "-qb", "lane");
    expect("the base: the highest version", baseOf(repo, "line-*"), "line-10");
    write("a/src/x.ts", "export const x = 2;\n");
    run("commit", "-qam", "committed");
    write("a/_spec/x.md", "staged\n");
    run("add", ".");
    write("a/src/y.ts", "export const y = 2;\n");
    write("b/src/new.ts", "\n");
    expect("touched: committed, staged, unstaged, untracked", touchedFiles(repo, "line-10"), ["a/_spec/x.md", "a/src/x.ts", "a/src/y.ts", "b/src/new.ts"]);
    expect("not staged, said", unstaged(repo)?.startsWith("not staged: a/src/y.ts, b/src/new.ts;"), true);
    const packages = readPackages(repo, ["a", "b"]);
    const graph = importersOf(repo, packages, workingFiles(repo, ["a", "b"]));
    const reach = (...f: string[]) => relatedTests(f, graph).map((t) => `${t.file} ${t.steps}`);
    expect("by imports, a package's exports and the name", reach("a/src/x.ts"), ["a/_test/x.test.ts 1", "b/_test/b.test.ts 1", "a/_test/far.test.ts 2"]);
    expect("a type's import is not a test's reason", reach("a/src/y.ts"), []);
    expect("a file a test reads", reach("a/_spec/x.md"), ["a/_test/y.test.ts 1"]);
    expect("dependents", withDependents(packages, [packages[0]!]).map((p) => p.name), ["@t/a", "@t/b"]);
    expect("within the seconds: the nearest always, then what fits", withinSeconds([{ file: "n", steps: 1 }, { file: "slow", steps: 2 }, { file: "far", steps: 3 }], { n: 1500, slow: 900, far: 300 }, 1, 2), ["n", "far"]);
  } finally {
    rmSync(dir, { recursive: true, force: true });
  }
  if (!wrong.length) console.log(`check --self-check: ${count} planted cases judged as expected`);
  finish("check --self-check", wrong);
}

await main();
