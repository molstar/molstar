// The recipes-run check (a spec's recipe runs verbatim as a test): a recipe is the `ts` block after a marker line
// `<!-- recipe: <name> -->` in a spec; a test reads it out of the spec and runs it, by a call
// `expectRecipe(new URL('<the spec, relative to the test>', import.meta.url), '<name>', …)`. The check fails a marked
// recipe that no test reads, a marker with no `ts` block after it, a name marked twice in one spec, and a test's call
// naming a recipe its spec does not mark. Why: a recipe no test runs rots with the API it shows, and a newcomer copies
// it first.
// The method's, not an instance's: any scaffold whose packages' specs mark recipes runs it. The instance's part is
// `<instance>/_checks/recipes-run.json`, required: `{ "specs": "<regex over spec paths>", "tests": "<regex over test
// paths>" }`. `--self-check` runs the rules over planted specs and tests.
// Usage: recipes-run.ts [root] --instance .scaffolds/<name> [--self-check]
import { existsSync, readFileSync } from "node:fs";
import { dirname, join, normalize } from "node:path";
import { finish, instanceFile, methodArgs, trackedFiles, usage } from "./lib.ts";

const { root: ROOT, instance: INSTANCE, flags } = methodArgs({ flags: ["--self-check"] });

/** The recipes a spec marks, by name, with the line each is on, and what is wrong with its markers. */
function marked(path: string, text: string): { names: Map<string, number>; problems: string[] } {
  const names = new Map<string, number>();
  const problems: string[] = [];
  const lines = text.split("\n");
  for (let i = 0; i < lines.length; i++) {
    const m = /^\s*<!-- recipe: ([\w-]+) -->\s*$/.exec(lines[i] as string);
    if (!m) continue;
    const name = m[1] as string;
    if (names.has(name)) problems.push(`${path}:${i + 1}: the recipe ${name} is marked twice`);
    names.set(name, i + 1);
    const next = lines.findIndex((l, j) => j > i && l.trim() !== "");
    if (next < 0 || (lines[next] as string).trim() !== "```ts")
      problems.push(`${path}:${i + 1}: the recipe ${name} has no \`\`\`ts block after its marker`);
  }
  return { names, problems };
}

/** The recipes a test reads: each call's spec, resolved from the test's folder, and the recipe's name. */
function reads(path: string, text: string): { spec: string; name: string }[] {
  const call =
    /expectRecipe\(\s*new URL\(\s*['"]([^'"]+)['"]\s*,\s*import\.meta\.url\s*\)\s*,\s*['"]([\w-]+)['"]/g;
  return [...text.matchAll(call)].map((m) => ({
    spec: normalize(join(dirname(path), m[1] as string)),
    name: m[2] as string,
  }));
}

/** Every problem of a set of specs and tests, by path. */
function check(specs: ReadonlyMap<string, string>, tests: ReadonlyMap<string, string>): {
  problems: string[];
  count: number;
} {
  const problems: string[] = [];
  const read = new Set<string>();
  for (const [path, text] of tests)
    for (const r of reads(path, text)) {
      read.add(`${r.spec}#${r.name}`);
      const spec = specs.get(r.spec);
      if (spec === undefined) problems.push(`${path}: reads a recipe of ${r.spec}, which is no spec checked here`);
      else if (!marked(r.spec, spec).names.has(r.name)) problems.push(`${path}: reads ${r.name}, which ${r.spec} does not mark`);
    }
  let count = 0;
  for (const [path, text] of specs) {
    const m = marked(path, text);
    problems.push(...m.problems);
    for (const [name, line] of m.names) {
      count++;
      if (!read.has(`${path}#${name}`))
        problems.push(`${path}:${line}: the recipe ${name} is read by no test (expectRecipe over this spec and name)`);
    }
  }
  return { problems, count };
}

if (flags.has("--self-check")) {
  const fence = ["```ts", "const x = 1;", "```"];
  const specs = new Map([
    ["p/_spec/a.md", ["# A", "<!-- recipe: read -->", "", ...fence, "<!-- recipe: orphan -->", ...fence].join("\n")],
    ["p/_spec/b.md", ["# B", "<!-- recipe: bare -->", "text, no block", "<!-- recipe: twice -->", ...fence, "<!-- recipe: twice -->", ...fence].join("\n")],
  ]);
  const tests = new Map([
    ["p/_test/a.test.ts", "expectRecipe(new URL('../_spec/a.md', import.meta.url), 'read', new URL(import.meta.url));"],
    ["p/_test/b.test.ts", "expectRecipe(\n  new URL('../_spec/b.md', import.meta.url),\n  'twice',\n  new URL(import.meta.url),\n);\nexpectRecipe(new URL('../_spec/b.md', import.meta.url), 'bare', u);\nexpectRecipe(new URL('../_spec/a.md', import.meta.url), 'gone', u);"],
  ]);
  const expected = [
    "p/_test/b.test.ts: reads gone, which p/_spec/a.md does not mark",
    "p/_spec/a.md:7: the recipe orphan is read by no test (expectRecipe over this spec and name)",
    "p/_spec/b.md:2: the recipe bare has no ```ts block after its marker",
    "p/_spec/b.md:8: the recipe twice is marked twice",
  ];
  const { problems, count } = check(specs, tests);
  const wrong = [
    ...expected.filter((e) => !problems.includes(e)).map((e) => `not reported: ${e}`),
    ...problems.filter((p) => !expected.includes(p)).map((p) => `reported, not planted: ${p}`),
    ...(count === 4 ? [] : [`counted ${count} recipes, planted 4`]),
  ];
  if (!wrong.length) console.log(`recipes-run --self-check: ${expected.length} planted problems reported, no other`);
  finish("recipes-run --self-check", wrong);
}

const { specs: specsAt, tests: testsAt } = instanceFile<{ specs?: string; tests?: string }>(
  ROOT,
  INSTANCE,
  "recipes-run.json",
);
if (!specsAt || !testsAt) usage(`${INSTANCE}/_checks/recipes-run.json: "specs" and "tests" (regexes) are required`);
const SPEC = new RegExp(specsAt);
const TEST = new RegExp(testsAt);
const specs = new Map<string, string>();
const tests = new Map<string, string>();
for (const f of trackedFiles(ROOT)) {
  if (!existsSync(join(ROOT, f))) continue;
  if (SPEC.test(f) && f.endsWith(".md")) specs.set(f, readFileSync(join(ROOT, f), "utf8"));
  else if (TEST.test(f)) tests.set(f, readFileSync(join(ROOT, f), "utf8"));
}
const { problems, count } = check(specs, tests);
console.log(`recipes-run: ${count} recipes in ${specs.size} specs, against ${tests.size} tests`);
finish("recipes-run", problems);
