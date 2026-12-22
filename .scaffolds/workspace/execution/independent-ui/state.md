# State: independent-ui   (updated 2026-12-22)

Branch: `claude/independent-ui-7597dc`   Base: `origin/master` at `51e60324c`

## Where it stands

Stages 0 and 1 are merged; the library's design is `.scaffolds/ui/design/independent.md`.

Pictures and measures of the base are taken; the tools and their README are kept outside the repository, their folder known to the
orchestrator.

## In progress

- CMD, `upstream/cmd`, `.claude/worktrees/iui-cmd`: fixed, in its second review.
- THEME, `upstream/theme`, `.claude/worktrees/iui-theme`: in its fix round.
- SEQALLOC, `upstream/seqalloc`, `.claude/worktrees/iui-seqalloc`: what Seq\* allocates a pan more than the base.

## Next

1. FIELDS and CMD reviewed, fixed, reviewed again (core) and merged; then INPUT and DOORS.

## Blocked

Nothing.

Stage 2 is done (`95b8ebf10`): merge checks of ui, struct, seq pass; both apps used by mouse and keys, Seq\* beside the base.
