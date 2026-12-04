# Brief: the slicing plan (one lane)

Model: strong (design). Base: `struct-viewer` after Gate 0's promotion (the designs in `design/`). Write one file,
`execution/foundations/slicing.md`; edit nothing else. Do not stage or commit.

## Why

The author: "After we agree on the design, ux principles, etc, we should figure out how to split the implementation
into multiple slices." The designs are agreed (Gate 0, as recommended, configurable when in doubt). The slicing plan
splits building them into works (slices), each a work folder of its own with its plan, lanes and gates, so the author
agrees the order once and each slice starts from it.

## Read first

1. `../../../design/README.md` and every design it lists; above all `features.md` (each row's plugin part and UI part:
   the scope), `packages.md` (the packages, their imports, the `@molstar/ui` additions table with each row's slice),
   `plugin-context.md` (slice 0's spike, the engine changes and when each lands), `composition.md` (the specs, the
   app), `views.md`, `extensions.md` (the extensions in the first version, late ones), `storybook.md`.
2. The code mocks: `packages/struct/storybook/src/_stories/design/code/` (the public API as types: what slice 1's
   headless plugin must make real).
3. The method: `../../../../_method/plan.md` (the plan template: stages, lanes, gates, measurements as budgets, testing
   strategy, order and parallelism) and `../../../../_method/loop.md`; the manifest `../../../principles/README.md`
   (testing lanes, performance, module size, the novice pass).
4. How Seq\* sliced its work, for the grain: `../../../../seq/execution/*/plan.md` (read two: `sixth-slice` and
   `fifth-slice`).
5. The repository's `AGENTS.md` (packages own their dependencies, the inventory, tests in three lanes, the changelog).

## What to write

`slicing.md`, terse (a rule and its reason; tables over prose):

1. **The road**: one table, every slice in order: id (`slice-0`, `slice-1`, …), its milestone in a line (what a person
   or host can do at its close), the designs it builds, the packages it creates or changes, its size (lanes, rough).
2. **Per slice**: what is built (the feature rows by area, `F-<AREA>-<n>` ranges, and their UI part or not), what
   `@molstar/ui`, `@molstar/core`, the engine and Seq\* gain in it (from packages.md's table and plugin-context's
   engine changes), its gate (what the author plays or measures to close it: a mock retired by its built view, a
   measurement, a story), its measurements (from the designs' performance lines), what it depends on and what can run
   beside it. Slice 0 is plugin-context's spike (headless, days, no UI). The first slice with UI ends with something the
   author can open in the app.
3. **Cross-cutting**: the hot files and who owns them per slice; the extensions' order (Model Archive and Command
   language first, the pattern every later extension follows); when the mocks are deleted (with their built view);
   when `.v6/changelogs/` entries and `breaking-v6-changes.md` lines are due; the novice pass; the deferred features
   (rows marked deferred) and where they would go.
4. **Open for the author**: the few choices the plan itself makes that are the author's (an order, a split), each with
   a recommendation, and the "configurable when in doubt" rule applied where it fits.

Every claim cites the design it comes from by file name. Never name the earlier Mol\* viewers.

## Checks

From the repository root: `git add .scaffolds/struct/execution/foundations/slicing.md` then
`node .scaffolds/_method/_checks/links.ts` (ok); unstage nothing else.

## Report

The road table; the five choices you think the author must look at; anything in the designs that made a split hard
(a design that is too big for one slice, a dependency loop).
