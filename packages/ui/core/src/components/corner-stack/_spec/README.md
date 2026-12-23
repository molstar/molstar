# Corner stack: the specification

`packages/ui/core/src/components/corner-stack/`: what an app's parts contribute to a corner of what they lie over (a
canvas, a drawing). Code comments cite its section (`corner-stack §1`).

| File               | What                                                               |
| ------------------ | ------------------------------------------------------------------ |
| `corner-stack.tsx` | `CornerStack`, `CornerPart`, `CornerStackMax`, `CornerStackLabels` |

## 1. The stack

- **A stack** (`CornerStack`: `parts`, each an `id`, a `view`, a `when`): a corner's contributed parts (a legend, a
  folded band's button) with its own chrome (`own`), at most `max` (a value or a state, default 2: the app gives 1 while
  compact), the rest behind a ghost "N more" after them and back with "Fewer" (`labels`: `more(n)`, `fewer`); a part's
  own `when` decides whether it counts; a part is made when it shows and disposed when it goes (one keyed list: a change
  of the parts around it keeps its view); "N more" and "Fewer" are one button while anything is left out, its label
  following (the focus on it stays), and the stack does not stay open once nothing is left out; its `corner` puts its
  own chrome on the corner's edge: first in a top corner, last in a bottom one, whose stack reads down too (the parts in
  their order, "N more", the own chrome), as the keyboard goes. Why there: opened, a bottom stack grows up, and the
  button stays under the pointer that pressed it. Why at most `max`: a corner never covers the content, however many
  parts an app contributes.
