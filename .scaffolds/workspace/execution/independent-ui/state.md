# State: independent-ui   (updated 2026-12-23)

Branch: `claude/independent-ui-7597dc`   Base: `origin/master` at `c2149e220`

## Where it stands

The library's design is `.scaffolds/ui/design/independent.md`.

Pictures and measures of the base are taken; the tools and their README are kept outside the repository, their folder known to the
orchestrator. The base's pictures are `before-a`: with animations allowed, since a cut text's look hangs on one.

## In progress

Nothing.

## Next

1. The maintainer clicks through both apps, reads the pull request's message, says when to push.
2. The maintainer's word on the fold-back; then the closing line.

## Blocked

Nothing.

All stages are merged; what each lane brought is in `findings.md`, the whole in the record.

The close. Every quick test (21,516) and medium test (1,111) passes. The 736 skipped in the medium run of ui, struct and seq: 703 are
quick tests lying in the same files, run in the quick lane; 33 need a GPU backend or are heavy. The 418 skipped beside the extensions' and
examples' tests are all Seq\*'s: the filter `examples` takes its folders too; 403 are medium and pass there, the rest heavy. No extension's
or example's test is skipped. Over both lanes 1,129 of 23,529 run in neither: about 860 need WebGPU, the others WebGL or the heavy lane, or
are opted out by name (40 of the list grammar's cases).

An undo on the final build beside the base, medians of 4 (ms), first: hide 7 and 7, colour 5 and 5, an added representation 1 and 4;
later ones: 16 and 15, 5 and 4, 5 and 3. As before, within the runs' own spread.

Pictures of the final build: the error's message takes two lines beside Retry and Show; no other visible change but one theme picture,
taken again.

The close checks: core and ui pass; seq passes (its consumers' tests ran over their time once, 34 s alone); struct passes but the heavy
bound of a keyword asked again, which fails on `c2149e220` alike (16 ms for 0.5); the workspace's own pass. Seq\*'s `test:perf` passes
whole. WebGPU on this Mac: 59 tests fail on `c2149e220`, 64 here; the files that differed, five runs on each side: the same tests fail on
both, at times, but one that failed once here.
