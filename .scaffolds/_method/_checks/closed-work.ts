/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The closed-work check (§reconcile-before-merge, §plan-and-checklist, §state-file; the rule "the fold-back is a step of
// every close"): a work folder under `<instance>/execution/` whose `state.md` ends with a `Closed` line
// - has a `foldback.md` that records the author's decision on a line of its own:
//   `Decided by the maintainer, <date>: <merged | merged in part | not merged>:` ("the author" in older folders). Writing it is required, merging it is not
//   (an exploration's lessons stay in its archive);
// - has no unticked line (`- [ ]`) in its `checklist.md`: Finalize runs, cuts or carries each item and ticks it so.
//   A folder closed before checklists existed has none and passes as before.
// It fails on the branch that closes the folder, while it can still be put right; a folder that got past it is exempted by name.
// In any folder, open or closed: no item is ticked after an unticked gate (`- [ ] GATE…`): a gate stands after
// what it judges, and nothing that goes on without it stands behind it.
// An open folder's `state.md` past STATE_WORDS words is noted, never failed: it holds the current state only, and
// history belongs in git, the checklist's ticks, `findings.md` and the record.
// The method's, not an instance's: every scaffold closes its work the same way. The instance's part is
// `<instance>/_checks/closed-work.json`, `{ "exempt": ["<work id>", ...] }`: closed folders whose problems only an edit
// could cure, and closed folders are never edited: what is found there is counted (`--history` lists it), not failed. One
// that does not say it is closed is noted: only a folder closed before the rule may be there. Absent, none is.
// Usage: closed-work.ts [root] --instance .scaffolds/<name> [--history] [--self-check] (self-check: planted folders,
// one per rule, each failing or noted as it should, and the folders that must pass passing).
import { existsSync, readdirSync, readFileSync, statSync } from "node:fs";
import { join } from "node:path";
import { exemptWork, finish, isClosed, methodArgs } from "./lib.ts";

const { root: ROOT, instance: INSTANCE, flags } = methodArgs({ flags: ["--self-check", "--history"] });
const WORK = `${INSTANCE}/execution`;
const STATE_WORDS = 600;

/** The decision line: who, when where given (a date is optional), and one of the three outcomes. */
const DECISION = /^\**Decided by the (?:author|maintainer)s?\**(?:, \d{4}-\d{2}-\d{2})?: (?:merged|merged in part|not merged):/m;
/** An unticked gate: `- [ ] GATE…`, bold or not (a lane named `GATE1-APPLY` is a lane, not a gate). */
const OPEN_GATE = /^\s*- \[ \]\s*\**GATE(?:\b(?!-)|:)/;
/** A ticked checklist line. */
const TICKED = /^\s*- \[x\]\s*(.*)$/i;
/** An unticked checklist line. */
const UNTICKED = /^\s*- \[ \]\s*(.*)$/gm;

/** A work folder's files, as text; a missing file is undefined. */
interface Folder {
  state?: string;
  foldback?: string;
  checklist?: string;
}

/** The problems and notes of one work folder. */
function judge(id: string, f: Folder): { problems: string[]; notes: string[] } {
  const problems: string[] = [];
  const notes: string[] = [];
  let gate: string | undefined;
  for (const line of (f.checklist ?? "").split("\n")) {
    if (gate === undefined && OPEN_GATE.test(line)) gate = line.trim().slice(6, 60);
    else if (gate !== undefined && TICKED.test(line))
      problems.push(`${WORK}/${id}/checklist.md: "${(line.match(TICKED)![1] as string).slice(0, 60)}" ticked after the unticked gate "${gate}": close the gate, or move it after what it judges`);
  }
  if (f.state === undefined) return { problems, notes };
  if (!isClosed(f.state)) {
    const words = f.state.split(/\s+/).filter(Boolean).length;
    if (words > STATE_WORDS)
      notes.push(`${WORK}/${id}/state.md: ${words} words, over ${STATE_WORDS}: rewrite it to the current state only (§state-file)`);
    return { problems, notes };
  }
  if (f.foldback === undefined) problems.push(`${WORK}/${id}: closed without a foldback.md`);
  else if (!DECISION.test(f.foldback))
    problems.push(`${WORK}/${id}/foldback.md: no "Decided by the maintainer, <date>: <merged | merged in part | not merged>:" line`);
  for (const m of (f.checklist ?? "").matchAll(UNTICKED))
    problems.push(`${WORK}/${id}/checklist.md: closed with an unticked item "${(m[1] as string).slice(0, 60)}": run it, cut it by the maintainer's word or carry it, and tick it so`);
  return { problems, notes };
}

/** An instance's folders judged: an exempt one's problems are history, one that does not say it is closed is noted. */
function judgeAll(folders: ReadonlyMap<string, Folder>, exempt: readonly string[]): { problems: string[]; notes: string[]; history: string[] } {
  const problems: string[] = [];
  const notes: string[] = [];
  const history: string[] = [];
  for (const [id, f] of folders) {
    const r = judge(id, f);
    (exempt.includes(id) ? history : problems).push(...r.problems);
    notes.push(...r.notes);
  }
  for (const id of exempt) {
    const f = folders.get(id);
    if (!f) problems.push(`closed-work.json: exempt "${id}" has no folder in ${WORK}: drop it`);
    else if (f.state === undefined || !isClosed(f.state)) notes.push(`closed-work.json: exempt "${id}" does not say it is closed: is it open? then put it right instead`);
  }
  return { problems, notes, history };
}

if (flags.has("--self-check")) {
  const closed = "Done.\n\nClosed 2026-01-01: records/w/2026-01-01-w.md,\nits fold-back decided the same day.\n";
  const decided = 'Decided by the author, 2026-01-01: merged: "yes".\n';
  const long = `# State\n\n${"word ".repeat(STATE_WORDS + 1)}\n`;
  const cases: [string, Folder, number, number][] = [
    ["closed, decided, all ticked", { state: closed, foldback: decided, checklist: "- [x] A (abc)\n- [x] FINALIZE (def)\n" }, 0, 0],
    ["closed, decided by the maintainer", { state: closed, foldback: decided.replace("author", "maintainer") }, 0, 0],
    ["closed before checklists", { state: closed, foldback: decided }, 0, 0],
    ["closed, an unticked item", { state: closed, foldback: decided, checklist: "- [x] A (abc)\n- [ ] GATE 2\n" }, 1, 0],
    ["closed, FINALIZE unticked", { state: closed, foldback: decided, checklist: "- [ ] FINALIZE: the close\n" }, 1, 0],
    ["closed, no foldback", { state: closed, checklist: "- [x] A\n" }, 1, 0],
    ["closed, no decision", { state: closed, foldback: "# Fold-back\n" }, 1, 0],
    ["open, unticked, short", { state: "# State\n\nNext: A.\n", checklist: "- [ ] A\n" }, 0, 0],
    ["open, long state", { state: long, checklist: "- [ ] A\n" }, 0, 1],
    ["closed, long state", { state: `${long}${closed}`, foldback: decided }, 0, 0],
    ["open, a lane ticked after an open gate", { state: "# State\n", checklist: "- [x] A\n- [ ] GATE 1\n- [x] B\n" }, 1, 0],
    ["open, a bold gate open, nothing after ticked", { state: "# State\n", checklist: "- [x] A\n- [ ] **GATE 1**\n- [ ] B\n" }, 0, 0],
    ["open, a lane named GATE1-APPLY", { state: "# State\n", checklist: "- [ ] **GATE1-APPLY** x\n- [x] B\n" }, 0, 0],
    ["open, the last gate open, FINALIZE ticked", { state: "# State\n", checklist: "- [ ] GATE: last\n- [x] FINALIZE\n" }, 1, 0],
  ];
  const wrong: string[] = [];
  for (const [name, folder, p, n] of cases) {
    const r = judge("planted", folder);
    if (r.problems.length !== p || r.notes.length !== n)
      wrong.push(`"${name}": ${r.problems.length} problem(s) and ${r.notes.length} note(s), expected ${p} and ${n}`);
  }
  // the exemption: a closed folder's problems are said, an open one's fail with it or without
  const bad = { state: closed, checklist: "- [ ] A\n" };
  const open = { state: "# State\n", checklist: "- [ ] GATE 1\n- [x] B\n" };
  const exempted: [string, Record<string, Folder>, string[], number, number, number?][] = [
    ["closed, exempt", { a: bad }, ["a"], 0, 2],
    ["closed, another exempt", { a: bad, b: bad }, ["a"], 2, 2],
    ["open, not exempt", { a: open }, [], 1, 0],
    ["open, exempt: its problem in history, and noted", { a: open }, ["a"], 0, 1, 1],
    ["exempt, no folder", {}, ["a"], 1, 0],
  ];
  for (const [name, folders, exempt, p, h, n = 0] of exempted) {
    const r = judgeAll(new Map(Object.entries(folders)), exempt);
    if (r.problems.length !== p || r.history.length !== h || r.notes.length !== n)
      wrong.push(`"${name}": ${r.problems.length} problem(s), ${r.history.length} in history and ${r.notes.length} note(s), expected ${p}, ${h} and ${n}`);
  }
  if (!wrong.length) console.log(`closed-work --self-check: ${cases.length + exempted.length} planted folders judged as expected`);
  finish("closed-work --self-check", wrong);
}

const exempt = exemptWork(ROOT, INSTANCE);
const read = (dir: string, file: string): string | undefined =>
  existsSync(join(dir, file)) ? readFileSync(join(dir, file), "utf8") : undefined;

const folders = new Map<string, Folder>();
const work = join(ROOT, WORK);
for (const id of existsSync(work) ? readdirSync(work) : []) {
  const dir = join(work, id);
  if (statSync(dir).isDirectory())
    folders.set(id, { state: read(dir, "state.md"), foldback: read(dir, "foldback.md"), checklist: read(dir, "checklist.md") });
}
const { problems, notes, history } = judgeAll(folders, exempt);
if (notes.length) console.log(`closed-work: ${notes.length} note(s)\n${notes.map((n) => `  - ${n}`).join("\n")}`);
if (history.length) console.log(`closed-work: ${history.length} in exempt closed folders (reported, not failed)`);
if (flags.has("--history") && history.length) console.log(history.map((h) => `  - ${h}`).join("\n"));
finish("closed-work", problems);
