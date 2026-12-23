/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The rule-budget check (§rule-budget, held on the method): a rule of the method's templates, its README or
// `.scaffolds/AGENTS.md` takes at most RULE_WORDS words, so a lesson appended to a rule shows at the merge that appends
// it, and `loop.md`, comments and all, at most LOOP_WORDS: it is read before every step, so what is added replaces
// something. A rule is one list item (a nested item counts on its own) or one paragraph, in a template's comments too, since a
// template's rules stand there; headings, tables and fenced blocks are not rules. It also prints `loop.md`'s words.
// The method's own files are what it reads, so it takes no instance.
// Usage: rule-budget.ts [--self-check], from the repository root (self-check: planted texts, judged as they should be)
import { existsSync, readFileSync } from "node:fs";
import { join } from "node:path";
import { finish, trackedFiles } from "./lib.ts";

const RULE_WORDS = 180;
const LOOP_WORDS = 1500;
const ROOT = process.cwd();
const words = (s: string): number => s.split(/\s+/).filter(Boolean).length;

/** A text's rules: each list item and paragraph, with the line it starts on. */
function rules(text: string): { line: number; text: string }[] {
  const out: { line: number; text: string }[] = [];
  let open = false;
  let fence = false;
  text.split("\n").forEach((raw, i) => {
    if (/^\s*```/.test(raw)) {
      fence = !fence;
      open = false;
      return;
    }
    const line = raw.replace(/<!--|-->/g, "").trim();
    if (fence || !line || /^(#|\|)/.test(line)) {
      open = false;
      return;
    }
    if (!open || raw.includes("<!--") || /^(-|\d+\.)\s/.test(line)) out.push({ line: i + 1, text: line });
    else (out[out.length - 1] as { text: string }).text += ` ${line}`;
    open = !raw.includes("-->");
  });
  return out;
}

/** The rules of a file past the budget. */
const judge = (file: string, text: string): string[] =>
  rules(text)
    .filter((r) => words(r.text) > RULE_WORDS)
    .map(
      (r) =>
        `${file}:${r.line}: "${r.text.slice(0, 50)}": ${words(r.text)} words, over ${RULE_WORDS}: condense it, split it into two rules, or move its how out (§rule-budget)`,
    );

if (process.argv.includes("--self-check")) {
  const long = "word ".repeat(RULE_WORDS);
  const cases: [string, string, number][] = [
    ["a rule at the budget", long, 0],
    ["a paragraph past it", `${long}more`, 1],
    ["an item past it over two lines", `- ${long}\n  more`, 1],
    ["a nested item counted on its own", `- ${long.slice(0, 500)}\n  - ${long.slice(0, 500)}`, 0],
    ["a rule in a comment", `<!-- ${long}\n     more -->`, 1],
    ["two paragraphs", `${long}\n\n${long}`, 0],
    ["a table row and a fenced block", `| ${long} more |\n\n\`\`\`\n${long} more\n\`\`\``, 0],
  ];
  const wrong = cases
    .map(([name, text, want]) => [name, judge("planted", text).length, want] as const)
    .filter(([, got, want]) => got !== want)
    .map(([name, got, want]) => `"${name}": ${got} problem(s), expected ${want}`);
  if (!wrong.length) console.log(`rule-budget --self-check: ${cases.length} planted texts judged as expected`);
  finish("rule-budget --self-check", wrong);
}

const files = trackedFiles(ROOT).filter(
  (f) => (/^\.scaffolds\/_method\/[^/]+\.md$/.test(f) || f === ".scaffolds/AGENTS.md") && existsSync(join(ROOT, f)),
);
const problems: string[] = [];
let count = 0;
for (const f of files) {
  const text = readFileSync(join(ROOT, f), "utf8");
  count += rules(text).length;
  problems.push(...judge(f, text));
}
if (!count) problems.push("no rule read: run it from the repository root, the files staged");
const loop = join(ROOT, ".scaffolds/_method/loop.md");
if (existsSync(loop)) {
  const n = words(readFileSync(loop, "utf8"));
  console.log(`rule-budget: loop.md, ${n} words`);
  if (n > LOOP_WORDS) problems.push(`.scaffolds/_method/loop.md: ${n} words, over ${LOOP_WORDS}: what is added replaces something`);
}
console.log(`rule-budget: ${count} rules in ${files.length} files`);
finish("rule-budget", problems);
