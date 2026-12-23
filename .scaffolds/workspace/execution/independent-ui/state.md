# State: independent-ui   (updated 2026-12-23)

Branch: `claude/independent-ui-7597dc`   Base: `origin/master` at `c2149e220`

## Where it stands

Stages 0 and 1 are merged; the library's design is `.scaffolds/ui/design/independent.md`.

Pictures and measures of the base are taken; the tools and their README are kept outside the repository, their folder known to the
orchestrator. The base's pictures are `before-a`: with animations allowed, since a cut text's look hangs on one.

## In progress

Nothing.

## Next

1. The maintainer clicks through both apps, reads the pull request's message, says when to push.
2. The maintainer's word on the fold-back; then the closing line.

## Blocked

Nothing.

Stage 2 is done (`95b8ebf10`): merge checks of ui, struct, seq pass; both apps used by mouse and keys, Seq\* beside the base.

Stage 3 is done: merge checks of ui, struct, seq pass; both apps used by mouse and keys. Its 89 pictures against stage 2's: muted text in
all, 21 with more (`tools/strong.mjs`), each traced to THEME, CMD or INPUT; one more line in the command help (M), and the ring's legend
by chance.

Stage 4 is done: merge checks of ui, struct, seq pass; 89 pictures against stage 3's, 68 differ, each by a merged lane (the scale line and
messages stand clear, names of tabs apart, the strip's Fold below it, text a pixel over); both apps used by mouse and keys: strip, panels
floated, moved, closed, opened, docked, undone, reset, a distance measured, 390 to 1440 px.

Stage 5, so far: SEQDOM's merge checks of ui, struct, seq pass; Seq\* used by mouse and keys on one story: hover card, selection, menu,
Escape, a range dragged, zoom, the keys panel.

SEQCMD: Seq\* keeps its own commands and keys. Gzipped, default and minimal viewer: 604.0 and 439.0 kB; with `CommandManager` 3.97 and
5.40 % more; with `keys` and `keymap` 0.53 and 0.70 % more for fewer than 100 lines gone.

NOVICE: four pages built and working from the specs alone; what stopped it: no example and no way to mount, a host's colors half applied,
no row under the pointer, names in specs that do not resolve. What read well: commands, `keepLayout`, `rootKeys`, history, taking an app
off and on (520 rounds, nodes and listeners constant).

START: the newcomer's first page from the README alone is 26 lines (57 before), 122 kB; the second 210 kB (303 before).

SLIM: Struct\*'s start 5789 kB, 1887.2 gzipped (base 5846, 1887.2).

The close, so far. Every quick test (21,516) and medium test (1,111) passes. The 736 skipped in the medium run of ui, struct and seq: 703 are
quick tests lying in the same files, run in the quick lane; 33 need a GPU backend or are heavy. The 418 skipped beside the extensions' and
examples' tests are all Seq\*'s: the filter `examples` takes its folders too; 403 are medium and pass there, the rest heavy. No extension's
or example's test is skipped. Over both lanes 1,129 of 23,529 run in neither: about 860 need WebGPU, the others WebGL or the heavy lane, or
are opted out by name (40 of the list grammar's cases).

An undo on the final build beside the base, medians of 4 (ms), first: hide 7 and 7, colour 5 and 5, an added representation 1 and 4;
later ones: 16 and 15, 5 and 4, 5 and 3. As before, within the runs' own spread.

Pictures of the final build: the error's message takes two lines beside Retry and Show; no other visible change but one theme picture,
taken again.

The close checks: core and ui pass; seq passes (its consumers' tests ran over their time once, 34 s alone); struct passes but the heavy
bound of a keyword asked again, which fails on `3e86572a9` alike (16 ms for 0.5); the workspace's own pass. Seq\*'s `test:perf` passes
whole. WebGPU on this Mac: 59 tests fail on `c2149e220`, 64 here; the files that differed, five runs on each side: the same tests fail on
both, at times, but one that failed once here.
