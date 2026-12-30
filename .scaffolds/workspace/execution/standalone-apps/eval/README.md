# Evals of `molstar-app`

Fresh agents get a small app and a person's request; a judge they do not see opens what they made with no network and uses
its controls. What the tasks are for: [plan](../plan.md#evals). **A round is asked for first**: it costs.

```sh
node prepare.mjs <folder outside the repository> [--models haiku,sonnet] [--runs 3]
node judge.mjs <that folder>
```

- `prepare` packs the CLI and what it needs as npm would have it, installs that, and makes a folder for each run with the app,
  and `prompts.json`: a prompt for each. Start one fresh agent of the named model on each prompt, a few at a time.
- `judge` prints a line a run, and why one failed; `?` is a page made without `mount`, whose picture has no words: look at
  the screenshot it names, and count it apart. `--only <text>` judges some.
- An agent sees its own folder and the installed packages; neither the judge nor this repository is named to it.
- Beside the verdict, write down from each agent's report: calls, wrong options, what it gave up, whether it said "done" of
  something the judge refused. That goes to `../findings.md`.
- **Then a diagnostic turn** (the author's trick, 2026-12-30): once a run is judged, ask its agent, which still has all of it in mind,
  what it read and skipped, why it took this way and not that one, what cost most and which one sentence, where, would have
  saved it, what it took for true unchecked. It runs nothing and changes nothing. Ask those that failed, struggled or missed an
  option; ask of what they did, without naming the answer. What it says of itself is a lead: look in the run whether it is so.
