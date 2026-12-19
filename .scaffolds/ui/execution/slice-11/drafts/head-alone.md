# A rest is the group's own: a column's head rests while the groups under it stay open

Draft for Gate 1 (N58). Agreed, it amends `design/shell.md` D2 (Folding in place) and shell §2 (Folds), §3.2 (the
rail), §3.3 (what a folded group draws).

## Intent

An app rests a group when its part has nothing to show now (`rest(group)`), and wakes it when it has (`wake(group)`).
Today the head of a side column (the right column's rail group, the left column's first group) folds the column whole,
whoever folds it: resting the head folds every group under it, though they have something to show. An app with a mode
that quiets a part (a focus mode that rests the scene's controls) loses the lower group it meant to keep (a plot under
the controls) along with it, and works around it by never resting a head.

With this, a rest folds only the group rested. A column folds whole when the person folds its head (as now), or when
nothing in it is left open (as now: every group rested, folded or hidden). The person's gestures are unchanged.

## Precedents

- **VS Code's side bar**: a view container's sections collapse one by one to their headers, and the bar closes whole by
  its own toggle; a section that collapses never closes the bar. Taken: a group's own fold is its own, the column's is a
  separate act. Not taken: its headers of every collapsed section always drawn (the rail already names the head's
  views: drawn twice).
- **JetBrains' tool windows**: a tool window hides to its stripe button while the windows beside it in the same side stay;
  the side is empty only once each window hid. Taken: a side is folded when nothing in it is open.
- **The shell as it stands** (§3.3): a lower group folds to its header inside its column; a column with nothing open
  folds whole. The head's rest becomes the same kind of fold as a lower group's.

## Decision

### H1. Who folds decides how far: a rest folds its group, the person's fold of a head folds the column

- **The part's fold (`rest`) is the group's own, wherever the group is.** A rested head folds to its strip; the groups
  under it stay as they are. Why: a rest says "this part has nothing to show now", which is true of the group, not of
  the column; folding the others hides what they show, for no act of anyone's.
- **The person's fold of a head is the column's**, as now (the head's fold button, ⋯'s Fold, a press on the open view's
  rail button): the column folds to its edge or into the rail. Why: the person folding the column they look at is the
  common act, and its gesture stays where it is.
- **The shell's own fold of a head is the column's**, as now (the crowded rule, §3.3: a column folded for the main
  area's room). Today it is a rest (`by: 'part'`) the rule tells apart by remembering it; it becomes a fold of its own
  (`by: 'shell'`), so a part's rest and the shell's fold read apart in the value. Why: the rule folds a column for room,
  never a group, and an app's `wake` must not unfold what the shell folded for room (today it does, and the rule folds
  it again in the same write).
- **A column with nothing open folds whole**, as now: its head rested and every lower group folded, rested or hidden.
  So an app that wants the column away rests each group, and it folds whole as the last rests.

### H2. What a head rested alone draws: its strip, never twice

- **The right column's head draws nothing in the column**: the rail is its strip already; its views keep their rail
  buttons, none selected (nothing of the head shows). The lower groups take the column's whole height. Why: a header
  over the lower groups would repeat the rail's buttons (D2, never twice).
- **The left column's head draws its 32 px header** at the column's top (its tabs, the unfold button), as a lower group
  folded there does; the lower groups take the rest. Why: the left column's head has no rail; its tabs are its strip.
- **A press on a rested head's button** (the rail's, or its header's tab or unfold) unfolds the head on that view: the
  person's act, as every press on a folded part is (`unfold`). The open view's rail button then folds the column, as
  now.
- **The column's width does not move** (the free rectangle, §2.1: a group folded to its header moves no edge); folded
  whole it is the edge's or the rail's, as now. The crowded rule counts the column as open while a group of it is.

### H3. The fold value and the operations

- `GroupFold` is `{ by: 'person' | 'part' | 'shell' }`. Where the group is and who folded it give what it folds: a
  head's `person` or `shell` fold folds its container (`isFolded` of a lower group reads those); a head's `part` fold
  folds the head alone (`FoldKind` `header`, drawn as H2). `columnFolded` reads a `person` or `shell` fold of the head,
  else nothing open.
- **The shell's fold** (`by: 'shell'`): made only by the crowded rule, unfolded by it once there is room, by the
  person's acts, and never by `wake`; never saved and never an undo step's (the rule's `persisted` opens it, as it opens
  its rest today), so a stored layout never holds it and `LayoutVersion` stays (a stored value with `shell` is refused
  as any unknown `by` is).
- `rest(group)` and `wake(group)`: unchanged signatures, the rest now the group's own. `fold(group)` (the person's):
  unchanged, a head's folds the column. `unfold(group, ref?)`: unchanged, a lower group under a person-folded head
  unfolds the column too.
- A head the part rested, then folded by the person (the column's fold from its rail button or its header's ⋯): the
  fold becomes the person's (`by: 'person'`), the column folds; `wake` then leaves it (D2: a part never unfolds what the
  person folded).
- The stored shape does not change: a part's rest is saved as today (`by: 'part'`, now read as the head's alone), a
  person fold as before.

### H4. The bottom home

The bottom's head is its only foldable group (a bottom group beside it has no fold place): nothing changes there.

## Defaults

**Mock**: `Design/Mocks/Head alone` in `packages/ui/core`'s Storybook (`shell/_stories/mocks/head-alone.tsx`): a crude
stand-in of a shell (a left column of two groups, a content stand-in, a right column of two groups and its rail), its
controls the app's rests and wakes, the person's presses on the rail, the headers and the edge; a switch between today
and the proposal. **Precedent**: VS Code's side bar sections (above).

What a reader sees with no setting: a rested right head leaves the column's lower groups at the column's whole height,
the rail as it was with no button selected; a rested left head leaves its 32 px header at the column's top.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| none | | the rest's reach follows who folds; nothing to set | an option per call (rejected below) |

## Rejected alternatives

- **An option on the call** (`rest(group, { alone: true })`, `fold(group, { alone: true })`, a fold `{ by, alone }`):
  keeps today's rest of a head, adds a second kind of head fold for an app to choose. Rejected for the recommendation: a
  rest that folds groups that have something to show is never what a part means, so the option would be on at every
  call; and a person's head fold that leaves the lower groups open needs a gesture nobody asked for. It is the answer if
  the author wants the person to fold a head alone too (question 2), or wants no third `by`: the crowded rule's rest
  then stays as it is.
- **The app moves the lower group out** (the plot made the head, or moved to another column, before the rest): works
  today, but moves the person's layout under them, and the move is undone by hand.
- **A mode of the shell** (a focus mode that folds what it names): one app's concept; the shell gives the mechanism.

## Consequences

- `layout-types.ts` (`GroupFold.by` gains `shell`), `crowded.ts` (its fold `by: 'shell'`, the set it remembers kept
  only for the order), `folds.ts` (`isFolded`, `containerFolded`, `unfoldColumn`, a `shellFold`/`shellUnfold` pair
  beside `restGroup`/`wakeGroup`), `fold-place.ts` (a rested head's kind), the docked tree's
  drawing of a head folded alone (`dock-tree.tsx`, `dock-folds.ts`), the rail's selected button (`rail.ts`), the left
  edge (drawn only when the column folds whole), the free rectangle's and the crowded rule's reading of a column, the
  compact sheet (a lower group's view under a rested head stays in it: `isFolded`).
- Shell §2 Folds ("the head of an edge container folds the container whole") and §3.3 change; D2's "Two kinds of fold"
  gains how far each reaches.
- An app that rests a head to put the whole column away now rests each group (no app in the repository does).
- A layout saved with a rested head and an open lower group opens, after this, with the lower group shown (before, the
  column folded): what the part rested is still rested.
- Focus: a rest moves no focus today (the part's act); a press on the person's fold keeps its rule (§3.2).

## Tensions

- **Who folds now says how far a fold reaches.** One rule (a group's fold is its own) would make the person's head fold
  the head's alone too, and lose the one-press column fold the rail gives; the two rules stay, said apart.
- **A rested right head draws nothing in its column**: the column shows groups whose head is not visible; the rail's
  buttons, unselected, are the only sign of it. A header would say it, but twice.

## Self-check

The claim: a part's rest is its group's. Negated: a part's rest is its column's, which explains today's behaviour and
the workaround (an app keeps a head open that has nothing to show). The inverse act (wake) unfolds only what the part
folded, in both worlds. Built: nothing yet; the mock plays both.

## In the specs

| Decision | Where |
|---|---|
| H1 a rest folds its group; the person's head fold folds the column | shell › 2 (Folds) |
| H2 what a head rested alone draws | shell › 3.3, shell › 3.2 |
| H3 the operations | shell › 2 (Folds) |

## Questions for the author

1. **The rule (H1, the crowded rule's fold made the shell's own, `by: 'shell'`) or an option
   (`rest(group, { alone: true })`, nothing else changed)?** Recommended: the rule; nothing in the repository rests a
   head to fold a column, and the value then says who folded what.
2. **Should the person fold a head alone too** (a ⋯ row "Fold this group" beside the rail button's column fold)?
   Recommended: not now; the person folds lower groups one by one and the column by its head.
3. **The right head rested alone: nothing in the column (H2), or its 32 px header** for symmetry with the left?
   Recommended: nothing; the rail names its views.
