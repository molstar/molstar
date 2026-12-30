# Plan: standalone apps

Work id `standalone-apps`. A command that helps an agent make its app stand alone, with Mol\* and the data in it, to publish or
hand over: small steps the agent takes as it needs, and one call that takes them all. The same out of the Struct\* viewer.

The author (2026-12-30): "add a CLI, what will be able to help the agent build a "package" (either zip file or directly in
some folder ) that contains all the assets required to publish the HTML page with the parts"; "we could all this export
directly in the struct* viewer too … "export it as standalone app" (this would likely have to be lazy loaded because of the
extra size)"; "the CLI could work either "ad hoc" as a helper, or provide packages "Stories viewer" too". Then: "MVSX is
just part of this. i would like the agent to be able to combine things with custom UI and scripts too, not just rely on the
parts. the parts should be extension of the app, and not necesarily the whole app." And: "it should be more like an
assistant to the agent, than the "full solution" (although a "full solution" should "work too")".

Before it: `agent-guides` (parts, the CDN files, the lesson as one HTML file), `stories-viewer`.

## Done when

- An app with a UI, scripts, a stylesheet and an npm package of its own, Mol\* in it by parts, is packed by one command and
  runs with the network off, from a server and from a disk, as one file of Mol\* and as one `.html`; as modules, from a server.
- An app that needs only a canvas is packed with only that, and is about 40% smaller for it.
- The same app made to stand alone by the steps alone, in the agent's own layout and build, with no `pack`.
- The same for an app that has a build (React, `@molstar/*` packages), as modules.
- A scene with three snapshots made in the viewer is exported, runs so too, and its session stands in an app with buttons of
  its own.
- An agent given an app and told "make it something I can send" does it from the guide alone, and knows by `check` that it
  works.
- The four guides in Storybook run, each package in them made by the command and there to download.
- Haiku and Sonnet do it too, from the CLI's own words and the guide (Evals).
- The viewer's start is not larger but for the extension's stub.

## The design

| Design | Lanes |
|---|---|
| [standalone-apps.md](../../design/standalone-apps.md) | all |

## Stages and lanes

### Stage 1: an app, packed

- **FILES** (normal): `PackedAssets`, an asset manager over the table; `assets` passed on by the canvas, `mount` and the
  element; the policy outermost; `molstar.files`.
- **MAKER** (normal): the extension's pure entry: the forms, the table written out, licences, zip.
- **STEPS** (normal): `runtime`, `data`, `check`, `zip`, `inline`: each on an app it did not make.
- **PACK** (normal, after STEPS): the steps in order, with the bundling, for a folder, an `.html` and a built app.
- **SLIDES-1** (normal, after PACK): the guides' shared frame; *An app of your own around a molecule* and *Send it, or put it on
  the web*, their app an example in `examples/`.
- **EVAL-1** (normal): the tasks and their runner, run on Haiku and Sonnet while the CLI's names and words can still change.
- Gate: the author packs an app of their own and sends it to somebody.

Try: `examples/parts-in-page`, then the guides' app: a table of variants, a filter and a plot beside the scene.

### Stage 2: stories and templates

- **ADDRESSES** (normal): every address of a document; failures told.
- **STORY-SCRIPT** (small): `mvs-story.global.js`, its budget.
- **TEMPLATES** (normal): `new`, `app` and `story`; a scene alone given to `pack`; `data --record`.
- Gate: the two templates, looked at on a desktop and a phone.

### Stage 3: out of the viewer

- **HOLD** (core): the title kept; what a session reads goes in the page's table (design §5: not `hold: 'all'`).
- **SESSION-SCENE** (core): a session in `mount` and in `<mvs-story>`.
- **EXPORT** (normal): `export.app` and its place in Export; what goes in, what cannot be drawn; the runtime's file beside
  the viewer in `scripts/deploy.js`.
- Gate: a scene exported by the author, then changed by their agent.

### Stage 4: told

- **SLIDES-2** (normal): *Only what the app needs* and *From the viewer to an app*; the first guide's slides on the one file.
- **GUIDE** (normal): the row in `molstar`'s map, the packages' READMEs, a docs page, the changelog; the storybook's lesson
  packed and linked from its page.
- **HOSTS** (small): the docs page "Put it on the web", each way tried once by hand; its pointer in `pack` and the export.
- **SMOKE** (normal): the packed tarballs, an app packed and run with the network off, in `smoke/`.
- **EVAL-2**: the novice pass: the same tasks again, with the guide, and those of Stages 2 and 3.

FILES and MAKER can run side by side; Stages 2 and 3 can too once Stage 1 is merged, but for TEMPLATES and EXPORT, which
share the story template.

## Evals

The author (2026-12-30): "we should eval the usage of the CLI on haiku and sonnet too to make sure it works well with weaker
models". Each run is a fresh agent in a folder of its own, with the packed CLI and a request in a person's words that does not
name the command's steps.

| Task | What it tries |
|---|---|
| "make it something I can send": an app with a table and a slider of its own, `molstar` by its CDN address | `pack`, one file |
| the same app, to be put on a web site | the choice of modules |
| an app that shows one structure and needs nothing else, to be as small as it can be | a composition of its own |
| an app with its own Vite build, "keep my build" | the steps, no `pack` |
| an app whose script computes one of its entries | `check` read and acted on |

- **Models**: Haiku and Sonnet, three runs a task each; a stronger one once a task, as the measure of the task itself.
- **Judged by the result**: the output opened with the network off, each control of the app used, by a script the agent does not
  see; the app's source unchanged. Noted beside it: calls, wrong options, what was given up, whether "done" was said of
  something that does not work.
- **What fails is fixed in this order**: a default, an error's words, the step's output, `--help`, then the guide. Why: every agent
  meets the first four.
- **Not tuned to the tasks**: EVAL-2 has two more that no lane has seen.
- About 40 runs a round; they cost, so each round is asked for. Never in CI.

## Research

None left open that a lane waits for.

## Measurements

| What | Command | Budget | Stage |
|---|---|---|---|
| `molstar-view.light.global.js` | as `molstar-view.global.js` | 2,250 kB gzipped; 2,129 at Stage 4 | 4 |
| `mvs-story.light.global.js` | as `mvs-story.global.js` | 7,200,000 B; 2,187 kB gzipped at Stage 4 | 4 |
| a small scene as one `.html` | `smoke/run.mjs app` | 4 MB; 2.9 at Stage 4, from 10.1 | 4 |
| `mvs-story.global.js` | the package's build (`budgets.json`) | 2,500 kB gzipped, from 2,280 today | 2 |
| `molstar-view.global.js` | `pnpm -C distributions/molstar run build` | its own, 3,200 kB, from 3,091 today; 3,180 at Stage 4 | 1 |
| tasks done, Haiku and Sonnet | the runner of EVAL-1 | EVAL-1 29 of 30; EVAL-2 12 of 14, after the fixes 28 of 28 | 1, 4 |
| the viewer's start | its build | today's and at most 2 kB for the stub | 3 |

## Gate 0

Agreed 2026-12-30 (the author: "Start stage 1"), the four open questions as recommended ([findings.md](findings.md)).

## Risks, and out of scope

- **FILES is under every read of a packed app**, and of no other: core and its manager are not changed. Its hard part is a
  relative address on a page from a disk, which the read policy refuses.
- **`packages/struct/mvs/stories` in one file** was built once by hand with esbuild, not by the repository's build.
- **From a disk** was tried in headless Chrome only. Safari and Firefox differ there: tried by hand in Stage 1.
- **Nothing is on npm yet**: until the release the CLI runs from the repository or packed tarballs.
- Out: hosting or uploading for the person, an editor for such apps, offline volume streaming, Seq\*-only apps in `new`
  (an app may still use `mountSequence`; it is in both files).
