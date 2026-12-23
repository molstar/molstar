# @molstar/ui: packages/ui/core

`@molstar/ui` is Mol\*'s shared UI: a JSX DOM runtime on `@molstar/core`'s reactive states (`dom/`), the shell
(`shell/`), the stage (`stage/`), the command layer and its menu (`commands/`), the status line (`status/`), the
selection grammar (`components/selection/`) and the components every app composes (`components/`). Its development
scaffold is [.scaffolds/ui](../../../.scaffolds/ui/AGENTS.md) (agent context, never cited by code: code, stories, tests
and specs cite the `_spec/` sections).

- **Invariant from the app layer**: the package holds general mechanisms an app composes; no app's concepts, words,
  defaults or modes, and no API only one app can use. A name must read right in an app with a different domain.
- **Imports go one way**, in five layers: `keys`, `text`, `picture`, `dom` and `input`, then `styles`, then
  `components`, then the models with their views (`forms`, `commands`, `log`, `history`, `status`), then `stage` and
  `shell`. What stands on a model lies with it, and what a lower layer needs of a higher one is handed to it as a prop.
  The table and its check: `scripts/workspace/ui-layers.mjs`, in `pnpm lint`. Why: an app that takes one part gets what
  it is made of and nothing else.
- **No barrel of core** (`@molstar/core/util`, `util/color`, `math/linear-algebra`): the module itself. Biome's rule for
  this package holds it. Why: a barrel loads all it names in a page that takes one part.
- **Every area's behaviour is in its `_spec/`** (`src/<area>/_spec/README.md`, `src/components/<part>/_spec/README.md`);
  a change that moves what a spec says updates it in the same commit.
- **Every new behaviour has a story** (`_stories/`) **and a jsdom test** (`_test/`).
- **The apps that compose it stay green**: Struct\*'s and Seq\*'s viewers, their stories and apps
  (`pnpm test:unit packages/ui/core packages/struct packages/seq`).
