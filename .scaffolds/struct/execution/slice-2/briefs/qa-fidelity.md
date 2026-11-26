# Lane QA-FIDELITY: v5's actions run, with their defaults, end to end

**Model**: strong (a sweep across the plugin's load and state commands and the views that run them). **Base**:
`struct-viewer` (`git reset --hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch
names, or a later one; stop otherwise). Branch `struct/qa-fidelity`. Beside you: QA-LAYOUT (layout rules, ui's
patterns, views' CSS).

**Why**: the author's look, 2026-11-26, at Home's Download density: "missing the default id for download too, and the
download doesn't work afterwards", then "seems like we have a lot of gaps in general". Two causes found by the
orchestrator: the density well's Id has no v5 example value (v5: `1tqn` for the X-ray sources, an EMDB id for EMDB);
and the stories run the plugin under `embeddedSecurityDefaults` (only the page's host), so `www.ebi.ac.uk` is refused
before any request ("the host www.ebi.ac.uk is not allowed", Retry and Show, nothing to allow it). Each lane's v5 table
was a map, never run. [loop.md](../loop.md) › Fidelity is run; [fixes.md](../fixes.md).

**Read first**: v5's actions in `packages/plugin/core/src/state/actions/` (`structure.ts`: DownloadStructure and the
others; `volume.ts`: DownloadDensity and its URL builders; `file.ts`) and the data sources they name; the plugin's load
features (`features/load/`, `features/volume/config.ts`, the entries), its security (`security/policy.ts`,
`hosts-prompt.ts`, `appSecurityDefaults`, `embeddedSecurityDefaults`) and spec › Security; the viewer's Home
(`views/home/`) and its fidelity test (`home-fidelity.test.ts`); how the Storybook's stories and the app create the
plugin (their security config).

**Items**, a commit at each, a test each that fails on the parent:

1. **Every v5 load action's defaults and examples**: each of v5's actions (structure, density, file, trajectory, data)
   and each source, server, variant and encoding: its default and example id in Home's well and the command's params
   as v5's (the density's `1tqn`, EMDB's id). Proof: a table test from v5's param definitions (read from v5's code,
   not copied), every default and example compared.
2. **The URLs built as v5 builds them**: for every source and option, the plugin's URL equals v5's builder's output
   for the same params (call v5's code in the test where it is importable, else its template read as data). Proof: the
   table test.
3. **Run end to end, without the network**: each action run from the viewer's Home through its command with a
   recording fetch port: the URL requested, the format parsed from a fixture of that kind (a CCP4/density-server
   fixture for density), the scene it makes (a volume with its default iso, a structure with its preset). Proof:
   tests per action; a list of v5 actions that cannot run headless and why.
4. **Security that lets a person load**: the Storybook's viewer stories and the app use `appSecurityDefaults` (public
   hosts, no credentials) unless a story is about embedding; a refused host from a person's own action offers
   "Allow once" (the hosts prompt) where the policy allows asking, and the message names the setting where it does not.
   Proof: tests (a refused host's notice has the action; the stories' config), the spec › Security amended.
5. **State actions reachable**: v5's other state actions a person used (from `packages/plugin/core/src/state/actions/`
   and the left panel's actions) listed with their command or the lane that owns them (STATE-TREE), none silently
   lost. Proof: the list in your report and `packages/struct/TODO.md`'s items for the orchestrator.

**How**: never the network (recorded fetches and fixtures); fixes fit the architecture (the load features, entries,
the security policy; no view building URLs); minimal code; nothing new in the plugin's minimal spec (check the minimal
row); code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/qa-fidelity`. Touches the plugin's load and volume features, entries, security, the
viewer's Home, the stories' and the app's plugin creation (the Storybook's support files), their tests and specs. Out
of scope: ui's patterns and views' CSS (QA-LAYOUT). Headers: the repository's rule (`@author` of the git user, year
range to 2026). Hot files never staged: the lockfile, manifests, configs, the work folder, `.v6/`,
`packages/struct/TODO.md`. Never `git stash`. Write only in your worktree and your own temporary space. Never touch the
network. Don't use the browser pane.

**Checks**, each its own command from your worktree's root, green only on exit 0 with a non-zero test count; every
test run filtered and always with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/struct packages/ui apps/struct-viewer <excludes>` (three times, one shuffled); `npx tsc -b`;
`npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`; `node scripts/workspace/check.mjs`;
`node packages/struct/_measure/sizes.mjs`; `pnpm -C apps/struct-viewer build`; the scaffold's citation check.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it), or the security change needs the author's word (a default
that widens what an embedding reads: report it).

**Report** (under 600 words): commits; each item with its proof; the defaults and URL mismatches found on the base;
the actions that can't run headless; the state actions' list; checks with exit codes and counts; the changelog text;
what to look at in the pane (Home's wells, a density download in the app with live data).
