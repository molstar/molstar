# State: independent-ui   (updated 2026-12-22)

Branch: `claude/independent-ui-7597dc`   Base: `origin/master` at `51e60324c`

## Where it stands

Stages 0 and 1 are merged; the library's design is `.scaffolds/ui/design/independent.md`.

Pictures and measures of the base are taken; the tools and their README are kept outside the repository, their folder known to the
orchestrator.

## In progress

- ACTION, `upstream/action`, `.claude/worktrees/iui-action`: first review's fixes done; a press waits its turn, then the second review.
- FLOAT, `upstream/float`, `.claude/worktrees/iui-float`: started from ACTION's `257d8951c`.

## Next

1. ACTION merged, then FLOAT; then FIND and TEXT.

## Blocked

Nothing.

Stage 2 is done (`95b8ebf10`): merge checks of ui, struct, seq pass; both apps used by mouse and keys, Seq\* beside the base.

Stage 3 is done: merge checks of ui, struct, seq pass; both apps used by mouse and keys. Its 89 pictures against stage 2's: muted text in
all, 21 with more (`tools/strong.mjs`), each traced to THEME, CMD or INPUT; one more line in the command help (M), and the ring's legend
by chance.
