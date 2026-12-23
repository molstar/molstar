# State: independent-ui   (updated 2026-12-22)

Branch: `claude/independent-ui-7597dc`   Base: `origin/master` at `51e60324c`

## Where it stands

Stages 0 and 1 are merged; the library's design is `.scaffolds/ui/design/independent.md`.

Pictures and measures of the base are taken; the tools and their README are kept outside the repository, their folder known to the
orchestrator.

## In progress

- INPUT, `upstream/input`, `.claude/worktrees/iui-input`: written, testing.
- DOORS, `upstream/doors`, `.claude/worktrees/iui-doors`: the same.
- THEME, `upstream/theme`, `.claude/worktrees/iui-theme`: in its fix round.

## Next

1. THEME, INPUT and DOORS merged: stage 3 ends; then ACTION.

## Blocked

Nothing.

Stage 2 is done (`95b8ebf10`): merge checks of ui, struct, seq pass; both apps used by mouse and keys, Seq\* beside the base.
