# State: independent-ui   (updated 2026-12-22)

Branch: `claude/independent-ui-7597dc`   Base: `origin/master` at `51e60324c`

## Where it stands

Stages 0 and 1 are merged; the library's design is `.scaffolds/ui/design/independent.md`.

Pictures and measures of the base are taken; the tools and their README are kept outside the repository, their folder known to the
orchestrator. The base's pictures are `before-a`: with animations allowed, since a cut text's look hangs on one.

## In progress

- SHELL, `upstream/shell`, `.claude/worktrees/iui-shell`: items 1 and 2 and the parts' models done and reviewed; the views now, then a second review.
- TOOLS, `upstream/tools`, `.claude/worktrees/iui-tools`: beside SHELL, its files apart (stage, tools, corners).

## Next

1. SHELL's views and TOOLS merged; the end of stage 4: both apps by hand, pictures, the report.

## Blocked

Nothing.

Stage 2 is done (`95b8ebf10`): merge checks of ui, struct, seq pass; both apps used by mouse and keys, Seq\* beside the base.

Stage 3 is done: merge checks of ui, struct, seq pass; both apps used by mouse and keys. Its 89 pictures against stage 2's: muted text in
all, 21 with more (`tools/strong.mjs`), each traced to THEME, CMD or INPUT; one more line in the command help (M), and the ring's legend
by chance.
