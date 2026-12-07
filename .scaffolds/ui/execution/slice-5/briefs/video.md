# Lane VIDEO: an MP4 is H.264; the saved file on the footer's row

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/video`. Beside you: FORMS-SWITCH
(`ui/forms-switch`: core's PD, graphics' params, ui's params form, Struct\*'s canvas look) and MENUS (`ui/menus`: ui's
toolbar and context menu); you never edit their files. After you: CROP edits the crop in `struct/run.ts`; leave the
crop's code as it is beyond what item 1 needs.

**Why**: the authors (`gaps.md`, The authors' morning feedback: "exporting MP4 … it can't be opened in MacOS
quicktime anymore; but in V5 … it was working"; "our fix"; decided: as recommended, the H.264 WASM encoder past the
browser's H.264; "the "save again" + X formatting in the export is ugly", decided: the clear kept, an `x` on the
footer's row). Diagnosed by the orchestrator in the preview: the authors' file is VP8 in an MP4 at 596×577.
`struct/run.ts` probes the codec at the frame's own sides (`encoderFor` at w0×h0); H.264 refuses an odd side, so the
format's pick ("H.264, else the first that encodes", `struct/encoders.ts`) takes VP8 without saying so; the even
rounding (`alignmentOf`) is then asked of VP8 (none). A frame past the browser's H.264 (4800×2700, 5120×2880 in the
preview) takes VP8 the same way. QuickTime Player plays no VP8, VP9 or AV1 in an MP4 (it does open WebM). Up to
4096×2304 the MP4 is H.264 (`avc1`, High) and plays.

**Read first**: the package's `_spec` (Encoders, EC-394, EC-396, EC-400); `struct/run.ts`, `struct/encoders.ts`,
`backends/mediabunny.ts` (`defaultCodec`, `canEncodeVideo`), `backends/h264-wasm.ts`, `struct-plugin.ts` (how a
backend is composed, lazily), `struct/viewer.ts` (the Animation side: the saved block), `struct/animation-model.ts`;
ui's `components/action-footer/action-footer.tsx` (`secondary`, `info`).

**Items**, each with a test that fails on its parent:

1. **MP4 is H.264 unless another codec is chosen**: for MP4 with no codec given, the sides are rounded to even before
   H.264 is probed (the plan's `rounded` as now, "577 → 576 px for H.264"); the format never takes another codec
   silently. A codec chosen by the person or the args (VP9 in MP4) stays possible, its label naming it ("MP4 (VP9)"),
   as now. Tests on a fake backend: an odd side plans H.264 at even sides; a backend refusing H.264 at a size does not
   plan VP8 for MP4.
2. **Past the browser's H.264, the H.264 WASM encoder**: where the WebCodecs backend cannot encode H.264 at the size
   (or has no WebCodecs), an MP4 renders with `H264WasmBackend`, loaded lazily (its chunk only when it is needed: a
   size row named in the report); the plan says which encoder ("H.264, in software" or as the footer words it, your
   call, short). Find the WASM encoder's own limit (its sizes and levels, from its source or a Node test without the
   network); past it, a refusal naming the largest size ("At most 4096 × 2304 for MP4"), never another codec. The
   composition: the Struct\* plugin part's backend option grows a fallback (or the WASM backend is the MP4 fallback by
   default where the WebCodecs one is composed): the option's shape and default in the spec.
3. **The saved file on the footer's row**: no block of its own (`data-video-saved`): the footer's info line says the
   file ("Saved 1tqn_spin.mp4 · 0.9 MB"), Save again is the footer's `secondary` action (muted text), and an icon button
   (Lucide `x`, ghost, named "Clear the file") ends the info line, clearing it back to the output line as ✕ does now. If
   `ActionFooter` has no place for the icon button, name what it needs in the report (it is ui's part: a prop added there
   is the orchestrator's to merge; you may add it in `packages/ui/src/components/action-footer/` only, its test and story
   with it, no other file of ui's).
4. **The browser case**: none in this package (no browser tier); the orchestrator plays an export in the preview and
   opens it in QuickTime Player at the merge. Your Node tests read the written MP4's sample entry (`avc1`) through the
   fake or the WASM backend, whichever runs without a browser.

**How**: a change to what an app draws lists every composition site (a search, in Struct\* and the apps: where the
video part is composed) and what changes there; a file grown past 800 lines is a question in the report; headers on
new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal
<david.sehnal@gmail.com>` added after the existing authors). The package's `_spec` updated with each rule (the codec
rule, the fallback, the saved row). A size budget is never met by loading late a control's name, the focus's place or
what a key does.

**Where**: a worktree on `ui/video` (`.claude/worktrees/ui-video`). Touches `packages/extensions/video-export/`
(its `src/` and `_spec/`), and `packages/ui/src/components/action-footer/` only if item 3 needs it. Hot files never
staged: `pnpm-lock.yaml`, every `package.json` (name the export entries and dependencies you need in the report),
`scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder
`scratchpad/video-lane/`, never another's. Write only in your worktree. Never touch the network. Never start
Storybook, a dev server or any server. Never use `git stash`. Never merge another branch into yours. Code, comments,
tests and specs never cite the scaffold (no `.scaffolds/` path, no design file or item names, no lane or slice
names).

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start; every size row past its baseline named in the report:

```sh
pnpm test:unit packages/extensions/video-export packages/ui packages/struct apps/struct-viewer
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
pnpm -C packages/ui styles:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
node scripts/workspace/check.mjs
pnpm -C packages/ui size
pnpm -C packages/struct/plugin size
```

**Commit as you go**: one commit an item (`git commit -- <paths>`), messages `Video export: …` (`@molstar/ui: …` for
the footer), the trailer `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` in its own paragraph at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 450 words): commits; each item with its proof and how its test failed on the parent; the WASM
encoder's limit and how you found it; the backend option's shape; each check with its exit code and test count; every
size row; every composition site and what changes there; export entries and dependencies needed; the changelog text.
