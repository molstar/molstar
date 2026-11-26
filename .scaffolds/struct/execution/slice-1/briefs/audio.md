# Brief: AUDIO (strong)

**Why**: the author (2026-11-26), on MOTM1's step 2: "the audio stuff for the stories isn't supported". The links
already map to `audio.*` (`features/snapshots/links.ts`); the commands, the model and the player were never built
(G-5).

**Read first**: `markdown.md` (Images and audio read through the policy; Snapshot step), `commands.md` (the `audio`
row and its table types), `composition.md` (`snapshots.behavior.stop-audio-on-step`), `edge-cases.md` EC-366, EC-367,
`features.md` F-SNAP-9, `security.md` (reads with origin `file`), the plugin's ports (how a host gives the plugin
DOM-only things, as the canvas host does).

**Items**:

1. **`models.audio`** (`src`, `state: 'idle' | 'loading' | 'playing' | 'paused' | 'failed'`, `time`, `duration`) and
   **`audio.play`/`toggle`/`pause`/`stop`/`close`** (transient), one player per plugin, as designed: `src` resolved
   like an image (the engine's URI resolvers: an `.mvsx` entry) and read through the policy as `file`; the engine's
   audio element not used. A feature of its own (`features/audio/`), in the default spec, lazy where it can be (the
   minimal bundle has ~2.7 kB of room: measure).
2. **A media port**: headless, `audio.*` reports `unsupported` (EC-366); a DOM host gives an `HTMLAudioElement`-backed
   port. The Storybook's real plugin passes it.
3. **The behavior** `snapshots.behavior.stop-audio-on-step` (off by default), and closing the story stops it.
4. **Tests**: the commands over a fake media port (state transitions, a refused host, a failing source, toggle with
   and without `src`), headless `unsupported`, the behavior on and off; the probes in `src/_test/api-types.ts`.
5. **Last, after the orchestrator says SCRUB is merged** (merge `struct-viewer` in then): the audio bar in the Story
   card's footer as `markdown.md` places it (play/pause, time, stop), in the Struct\* MolViewSpec stories; MOTM1's
   links play its narration in a visible pane. Until then, stop before item 5 and report.

**Where**: worktree `.claude/worktrees/audio` on `struct/audio` (made and installed), base `4aeb9d5c6`. Touches
`packages/struct/plugin/src/features/audio/**`, `spec-default.ts` (one line), the plugin's ports, the plugin `_spec`,
the Storybook's real-plugin support for the port; item 5 the stories' stage. Out of scope: `features/mvs/**`
(MVSPARITY), the snapshots feature and `packages/ui/src/components/playback` (SCRUB). Headers per the root `AGENTS.md`.
Dependencies: none new; stop and ask if one is needed.

**Checks**: filtered to your folders, always with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`; never unfiltered. The type
checks, `pnpm lint`, `pnpm format`, `node packages/struct/_measure/sizes.mjs` (read the rows), `no-design-citations`.
One agent in the browser pane at a time: your own Storybook port, stopped at the end.

**Report** (under 300 words): commits, items with their tests, sizes, what you saw in the pane.
