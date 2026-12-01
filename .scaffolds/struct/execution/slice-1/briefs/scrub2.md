# Brief: SCRUB2 (strong): the playback bar, the author's first iteration

**Why**: the author's answers (2026-11-26) to SCRUB's six questions:

1. "make it more compact (with the 'scrubber' being expandable) and use the top left corner instead"
2. Loop override: "maybe can add it later" (in `packages/struct/TODO.md`; not this lane).
3. "we should use a different icon, like 'rewind' or something for the scrubbing"
4. The Story card's scrubber vs the stage's: "maybe we make this configurable instead? or just keep the scrubber just
   in the story card? maybe that would be a better design"
5. Global keys: "configurable via behavior as anything else"
6. "should prolly not show it at all for things that don't have the animation. but ad 4 .. might need a reconcile"

**Items** (design first, in `views.md`'s Playback bar and Story card, every number and choice a configuration item):

1. **Reconcile 1, 4 and 6 into one design** and recommend it: where the scrubber lives (the Story card, the stage's
   top-left corner, or both, chosen by `viewerSpec.playback.*`), what the default is and why (the UX principles), and
   what shows on a step with no animation (nothing of the animation's controls). Write the recommendation and the
   alternative into the design; build the recommended default, the other placement behind its config item.
2. **Compact**: the bar collapsed to its step controls plus one control that expands the scrubber (keys and
   pointer; the expanded state remembered per viewer, not per session); in the stage, the top-left corner, clear of
   the toolbar, the axes and the scale bar; on a phone too.
3. **The animation's own icon**: distinct from the story's Play (a rewind or replay glyph for "play this step's
   animation from the scrubber"), from the icon set `@molstar/ui` already generates; the tooltip says what it does.
4. **Keys as a behavior**: the bar's keys (play/pause, previous/next, step the scrubber) through the plugin's key
   bindings model, registered by the feature that owns them as a behavior with its id and config, listed in
   composition.md's behaviors table; off or on by default as the keys design says.
5. **Seen** in a visible pane, light and dark, desktop and phone: the Animation and MOTM1 stories, and the
   `@molstar/ui` playback stories updated (the compact and expanded states; a step with no animation).

**Fits the architecture** (the author: "don't make these as 'local' changes"): placement and keys through
`viewerSpec`, the behaviors registry and the key bindings model; nothing wired in the Storybook only. A missing
mechanism is a question in the report, not a local invention.

**Where**: worktree `.claude/worktrees/scrub2` on `struct/scrub2` (made and installed), base `b09f33736`. Touches
`packages/ui/src/components/playback/**`, the snapshots feature, the Storybook's story stage and stories, the designs
named above, the changelog entries. Out of scope: `features/mvs/**` (MVSPARITY), the audio feature and the Story
card's footer (AUDIO). Headers per the root `AGENTS.md`.

**Checks**: filtered to your folders, always with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`; never unfiltered. The type
checks, lint, format, `pnpm -C packages/ui styles:check`, `icons:check`, `node packages/ui/_measure/sizes.mjs`,
`no-design-citations`. One agent in the browser pane at a time: your own Storybook port, stopped at the end.

**Report** (under 300 words): commits, the reconciled design and its recommendation, the story ids, questions.
