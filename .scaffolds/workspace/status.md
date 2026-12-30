# The v6 workspace: status

The repository as a whole: its packages and their checks, the builds, the test lanes, the smoke checks and the
release. This scaffold holds the v6-wide plans and designs, written before the method, and the build work folder.

## Built

| Area | What stands | Read |
|---|---|---|
| scaffold | the instance, its manifest, its checks | [principles/README.md](principles/README.md), [AGENTS.md](AGENTS.md) |
| v6 | the proposal, the architecture, the npm/JSR distribution | [plans/design-summary.md](plans/design-summary.md), [plans/design-architecture.md](plans/design-architecture.md), [plans/design-fasttypes.md](plans/design-fasttypes.md) |
| workspace | the pnpm workspace, packages, exports, the checks, the smoke consumers | [plans/workspace-prototype.md](plans/workspace-prototype.md) |
| build | module workers, a dependency's copied files, the bundled licences; `check:workspace` after `tsc -b` alone | `execution/build-slice-1/` |
| tests | mounted UI disposed between tests | [plans/test-mount-cleanup.md](plans/test-mount-cleanup.md) |

## Open

| Work | Items | Where |
|---|---|---|
| v6 | the remaining architecture and release work | [plans/checklist.md](plans/checklist.md) |
| workers | web workers: proposed, a first use | [plans/workers.md](plans/workers.md) |
| plugin size | the minimal Struct\* plugin is 1,265 kB gzipped; the canvas's parts are done (a part, or its opt-in lazy loader), one backend is next | [plans/plugin-size.md](plans/plugin-size.md) |
| agent guides | guides in the published packages for agents building with Mol\*: being built; the first stable release needs them | `execution/agent-guides/` |
| stories viewer v2 | the MolViewSpec stories app on Struct\* and `@molstar/ui`, at `stories-viewer/v2/` beside v1: built; the author's look is left | `execution/stories-viewer/` |
| standalone apps | an app of one's own (its UI and scripts, Mol\* in it) packed with its data to publish or hand over, by a command and out of the Struct\* viewer: design agreed, stages 1 and 2 built, stage 3 under way | [design/standalone-apps.md](design/standalone-apps.md), `execution/standalone-apps/` |
| release | 6.0.0-dev.1: the Struct\* and Seq\* packages public, publish metadata, a local registry rehearsal, the publish | not yet, a branch of its own later (the author, 2026-12-24) |

## Next

The polish of Struct\* and Seq\*, and what agents need to build apps on Mol\*
([plans/struct-polish.md](plans/struct-polish.md)). The release is not next.
