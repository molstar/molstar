# Lane CROP: even video crops, an Expand margin, an Auto-crop fitting the animation

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/crop`. Beside you: CANVAS (`ui/canvas`: Struct\*'s canvas feature, `spec.ts`, `views/looks/`, `views/settings/`, the app) and STAGE (`ui/stage`: ui's `stage/`, the rail, Struct\*'s `scale-bar-box.ts`); you never
edit their files.

**Why**: the authors (`gaps.md`, The authors' morning feedback: "should we snap the resolution to even sizes too? it's
created by the cropping anyway. also … add expand to cropping too so the auto-crop could be used for animation
export"; decided as recommended, both). VIDEO (merged) rounds an MP4's sides to even before H.264 is asked; the odd
side comes from the crop box, which shows one size and encodes another. Today an Auto-crop with an animation is the
whole frame (the video export's spec, EC-396).

**Read first**: Struct\*'s plugin spec › Export (the image request, its crop), `features/export/plan.ts` (`crop`,
`frameRegion` if there), the viewer spec › Export (Outputs, the crop's rows), `views/export/`; the video export's
`_spec` (EC-394, EC-396) and `struct/run.ts`.

**Items**, each with a test that fails on its parent:

1. **A video's crop box even**: for a video (and only where the encoder needs it: H.264/H.265), the crop box's sides
   are rounded to even outward (a pixel more of the frame; inward only at the frame's edge), before the plan, so the box
   drawn in the preview is the size encoded and the footer's "577 → 576 px" note no longer appears for a crop; an
   image's crop unchanged.
2. **An Expand margin**: the crop (Auto and a drawn box) takes a margin around it (a row in Export's crop: px or a
   share of the box, your call, said in the spec; default 0), clamped to the frame; for images and video; the request
   carries it (`crop`'s shape extended additively); a test of the plan's box with a margin, clamped at an edge.
3. **An Auto-crop fitting the animation**: with an animation, Auto-crop is the box every frame's drawing fits: for a
   spin or a rock, the scene's bounding sphere as drawn (projected at the frame's camera: a rotation about its centre
   keeps the outline inside it); for a story or a trajectory, the union of the drawn boxes of sampled frames (how many,
   said in the spec; sampled before rendering, the person's view put back), then the margin. EC-396's whole frame goes.
   Tests on the testing canvas: the box for a spin contains the sphere's projection; a story's union of two scenes.

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\*, Seq\* and the
extensions) and what changes there, the app's tests on the real part; a file grown past 800 lines is a question in the
report; headers on new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal
<david.sehnal@gmail.com>` added after the existing authors); every rule in its package's `_spec` in the same commit. A
public API change beyond the brief is a question, not a change (ui, Struct\* and Seq\* are unreleased: no shims, no
breaking entries). A size budget is never met by loading late a control's name, the focus's place or what a key does.

**Where**: a worktree on `ui/crop` (`.claude/worktrees/ui-crop`). Touches Struct\*'s `packages/struct/plugin/src/features/export/`, `packages/struct/viewer/src/views/export/`, the video
export's `src/struct/run.ts` (and its `_spec`), their specs and tests. Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report),
`scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder
`scratchpad/crop-lane/`, never another's. Write only in your worktree. Never touch the network. Never start
Storybook, a dev server or any server. Never use `git stash`. Never merge another branch into yours. Code, comments,
tests and specs never cite the scaffold (no `.scaffolds/` path, no design file or item names, no lane or slice names).

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start; every perf or size row past its baseline named in the report:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq packages/extensions
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
pnpm -C packages/ui styles:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
node scripts/workspace/check.mjs
pnpm -C packages/ui test:perf
pnpm -C packages/ui size
pnpm -C packages/struct/plugin size
```

(`pnpm -C packages/struct/plugin size`'s `engine, default` row fails on the base, 1402.1 against 1393: report it, it is
not yours.)

**Commit as you go**: one commit an item (`git commit -- <paths>`), messages ``Struct*: …` (`Video export: …` for the video export) …`, the trailer
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` in its own paragraph at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 450 words): commits; each item with its proof and how its test failed on the parent; each check with
its exit code and test count; every size and perf row; every composition site of a changed part and what changes there;
export entries needed; the changelog text.
