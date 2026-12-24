# Lane START: what stopped the newcomer

**Size**: normal. **Base**: the head the orchestrator gives, on `upstream/start`. SLIM works beside it: Struct\*'s start gets no heavier.

**Goal**: someone who has only the package from npm has a page with a button, a tip and a menu, in a theme, from the README's first
example; and the names the specs give are true.

**Read first**: the four pages of `upstream/novice` (`git show upstream/novice:examples/ui-novice/src/…`): what they had to write
themselves is the measure; `independent.md`; `dom/_spec`, `elements/`, `styles/_spec`.

**Work**

1. **One way to start**: a function that mounts content into a host's element with the sheets, the ground, ink and font, a theme, and
   tips, and gives back what takes it off (`mount.ts` of the newcomer is most of it; `UiElement` and `UiPart` stay for elements and
   React, and share it). It brings no shell and no icon set.
2. **The README**: the install, the `jsxImportSource`, that example whole, the theme and a host's own colors, a table of the entries by
   what one wants (a part, a menu, commands, the shell, the stage, React), links to the specs in the repository, since the package
   leaves them out. The example is a file a test type-checks and runs, not a text that ages.
3. **A host's colors**: tokens set on the element with the theme restyle all of it, its surfaces too, and the spec says on which
   element. A picture in a host's page, light and dark.
4. **A table says which row the pointer or the focus is on**; `FloatingCard`'s doc and spec name `Floating` for one that follows, and
   its Fold is the app's choice.
5. **True names**: every `@molstar/ui/…` a spec or a doc comment gives resolves (a check in `scripts/workspace` or the specs' own, not
   by eye). `title` names `installTooltips`; `OwnAction.keys` says it only shows; the icons' names have a list one can find, and a
   row's `icon` is typed like a button's; the menu story says of a greyed row what the spec says.
6. **Weight**: `Table`, `StatusLine`, `FloatingCard` bring no icon set (their own marks by module, the caller's by `IconOnDemand`).
   Undo by its key without the command layer: if the library has the way, the README says it; if not, the smallest that does it.
7. `CommandManager` without `formats`; a menu's `danger` row: as the spec says, and if it says nothing, a look that tells it apart.

Not here: where a dragged view lands, and where a floated one first opens (as in Struct\*).

**Checks**: the usual, at the last commit. `examples/ui-novice` is not committed; its pages 1 and 2 written again by the README alone
are the proof: their lines and sizes before and after.
**Report**, under 250 words: each item, the first example as it stands, sizes, the changelog text.
