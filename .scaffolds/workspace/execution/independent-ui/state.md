# State: independent-ui   (updated 2026-12-22)

Branch: `claude/independent-ui-7597dc`   Base: `origin/master` at `51e60324c`

## Where it stands

Stages 0 and 1 are merged; the library's design is `.scaffolds/ui/design/independent.md`.

Pictures and measures of the base are taken; the tools and their README are kept outside the repository, their folder known to the
orchestrator. The base's pictures are `before-a`: with animations allowed, since a cut text's look hangs on one.

## In progress

The close: checks, pictures, both apps by hand.

## Next

1. The pull request's message; FINALIZE.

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
