# State: independent-ui   (updated 2026-12-22)

Branch: `claude/independent-ui-7597dc`   Base: `origin/master` at `51e60324c`

## Where it stands

Stages 0 and 1 are merged; the library's design is `.scaffolds/ui/design/independent.md`.

Pictures and measures of the base are taken; the tools and their README are kept outside the repository, their folder known to the
orchestrator. The base's pictures are `before-a`: with animations allowed, since a cut text's look hangs on one.

## In progress

- FLOAT, `upstream/float`, `.claude/worktrees/iui-float`: second review's fixes under way; then read by the orchestrator and merged.
- FIND, `upstream/find`, `.claude/worktrees/iui-find`: items 3 to 5 done at `9bb632927`; 1 and 2 after FLOAT, then its review.
- TEXT, `upstream/text`, `.claude/worktrees/iui-text`: items 1 and 2 done at `0c8dfe252`; 3, the tips and FLOAT's and FIND's cut text after them.

## Next

1. FLOAT merged; the rest of FIND and TEXT; then SHELL.

## Blocked

Nothing.

Stage 2 is done (`95b8ebf10`): merge checks of ui, struct, seq pass; both apps used by mouse and keys, Seq\* beside the base.

Stage 3 is done: merge checks of ui, struct, seq pass; both apps used by mouse and keys. Its 89 pictures against stage 2's: muted text in
all, 21 with more (`tools/strong.mjs`), each traced to THEME, CMD or INPUT; one more line in the command help (M), and the ring's legend
by chance.
