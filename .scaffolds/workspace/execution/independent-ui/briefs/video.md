# Lane VIDEO: the video encoder without a viewer

**Size**: normal. **Base**: the head the orchestrator gives, on `upstream/video`, in a worktree of its own.

**Goal**: an app that has frames, on a canvas or on the GPU, encodes a video with this package and installs neither a viewer nor
the plugin's UI.

**Read first**: `plan.md` item 16; `packages/extensions/video-export` whole, with its `package.json`; the release rules on peers
(`AGENTS.md`, `scripts/workspace/release-rules.mjs`).

**Items**, a commit each, red test first:

1. **An entry of its own** for the encoder and its backends (Mediabunny, frames kept on the GPU; the H.264 one), importing nothing of
   the engine, the viewers or either UI. A test reads its imports, types too, and fails on a planted one.
2. **Peers** that only the other entries need are optional, if the release rules can say so; else say what stands in the way and
   the smallest change. No API of v5 breaks; what moves keeps its published names.
3. **What it takes** is an app's: size, frame rate, quality, a source of frames, progress, a stop; no plugin, no state tree. The
   package's own paths (classic UI, Struct\*) use the same entry.
4. **An example of use** in the package's README, type-checked or run by a test.

**Files**: `packages/extensions/video-export`, the release rules only for item 2. Not: `packages/graphics`, `packages/ui`,
`packages/struct`; `pnpm-lock.yaml` (say what it needs).
**Checks**: touched tests; `tsc -b`; `pnpm lint`, `check:workspace`, `version:check`; a short video made by script in headless Chrome
through the new entry alone, decoded again: its frames, size and length right. **Rules**: the loop, Always.
**Report**, under 250 words: the entry's shape and what it brings along (kB), the peers, the proof, the changelog text.
