# Lane THEME: the theme and its tokens for a drawing

**Size**: normal. **Base**: the head the orchestrator gives (LAYERS and SEQOWN merged), on `upstream/theme`, in a worktree of its own.

**Goal**: what is drawn on a canvas has the theme's colours in all of them, by one reader any app can use.

**Read first**: `reports/ui-d` sections 1.3, 3, 7.2 and decision 2; `independent.md`, the look layer; `styles/_spec`.

**Items**, a commit each, red test first:

1. **In `styles/`**: follow the theme (one watcher, a host's own change included), a CSS colour to a number (one parser), tokens
   read as colours for a drawing, a theme list with names, light or dark, and a choice the app keeps. Fonts measured
   right inside a shadow root.
2. **Seq\*'s colours come from it**; `canvas/css-tokens.ts` and its watcher go. What BUGS did for the window, navigators and rail
   stays true; the canvas is right in blue and high contrast as well.
3. **Struct\*'s theme list, watcher and probes** use it; its band's and toolbar's accent in high contrast is the theme's.
4. **One token** for the edge and shadow of what floats; tokens read but never defined are defined or gone.
5. **Muted text** at 4.5:1 on every fill it lies on, in every theme: a test computes it from the tokens.

**Files**: `packages/ui/core/src/styles/**`, Seq\*'s and Struct\*'s readers of it. Not: graphics' own colours.
**Checks**: touched tests; `check edit` for ui, seq, struct; pictures of both apps in every theme, compared; Seq\*'s frame time and
allocation guards (`test:perf`), since a drawing reads these. **Rules**: the loop, Always.
**Report**, under 350 words: the API, what left the apps, every picture that differs and why, the changelog text.
