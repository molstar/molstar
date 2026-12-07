# Briefs: foundations, the mock lanes

Four lanes build the drafts' mocks for gate 0b. Each brief is a lane's items; this page is what every mock lane shares.

**Base**: `ui/scaffold` at the orchestrator's head (`git log --oneline -1` shows the scaffold's commit or later; stop
otherwise). Branch `ui/mocks-<lane>`, in a worktree of your own.

**What a mock is** (§interactive-mocks, the manifest's Mocks line): crude on purpose, fake data, plain DOM where the
package has no part, the package's public parts (`@molstar/ui/*` exports) where they already do the job, no
performance work; one story a gesture, working where the draft speaks (what is seen; what a press, a drag, a hover, a
key does; what a menu offers). A mock is played by the authors at gate 0b; the built behaviour later replaces it and
deletes it.

**Where**: `packages/ui/src/_stories/design/mocks/<topic>/` only (the package's `./_stories/*` export is null, so
nothing publishes). Story titles `Design/Mocks/<Topic>/<Gesture>`. No module outside `mocks/` imports a mock; a mock
never changes a package file (a gap it meets goes in the report). A mock's notes may name the draft it plays (the
mocks are exempt from `no-design-citations`). Headers: the Mol\* header with `@author David Sehnal
<david.sehnal@gmail.com>`, the year 2026. Never touch the network, the lockfile, `package.json`, the work folder.

**Invariant from the app layer** (manifest, §app-invariant): stand-in views and data are neutral ("Notes", "Outline",
"Files", "Properties", "Chart", a coloured canvas of shapes); no domain of any app (no molecules, structures, cells,
sequences), no app's view names.

**Each story**: a doc comment saying the gesture, what to try and what should happen (the draft's words), and light and
dark (`ThemePair` from `_stories/support.js`). A headless twin per lane (a jsdom test under
`packages/ui/src/_stories/design/mocks/<topic>/_test/`, quick lane) driving each gesture once with the browser's event
order, so the mock keeps working until it is deleted.

**Checks**, each its own command, green on exit 0 with a non-zero count: `pnpm test:unit packages/ui/src/_stories/design/mocks/<topic>`;
`pnpm -C packages/ui typecheck:storybook`; `pnpm lint`; `node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui`
(after `git add`). Look at every story in the browser on your own Storybook port (`pnpm --filter @molstar/storybook exec storybook dev -p <port> --ci --no-open`,
a port from 6010 up), light and dark, with real pointer events, no console errors.

**Commit as you go**; **stop** when the checks are green, or a check failed twice after a fix, or a step is refused.

**Report** (under 500 words): commits; each item with its proof; each check with its exit code and count; what each
story shows and how to play it; gaps in the package the mock met; what the draft left open that the mock had to pick
(each a question for gate 0b).
