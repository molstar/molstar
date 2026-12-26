# Action footer: the specification

`ActionFooter` (`action-footer.tsx`): the last row of a block with a form (styles §5, §8.4: its place and columns). The
rules the code relies on and why.

## 1. The action

- **One action at the end** (`action`, action §1: its own, or a command's read through `source`), on the accent's fill
  as a primary `Button`; set defaults (`onReset`) in the icon slot, a quiet `info` line, a lesser `secondary` action
  before it on the control fill (styles §8.5: words that can be pressed; an action too; with a `reason` it cannot run:
  `aria-disabled`, said, a press does nothing; Clear all with nothing to clear). Enter in a one-line field of the block
  applies it.
- **`secondary.shown`**: while false the lesser action is not drawn (an action on a result, only while there is one);
  default drawn.
- **`dismiss`**: an icon button (Lucide `x`, ghost: no fill, subtle until hovered or focused) right after the info
  line's text, named by its `label` (its `aria-label` and tooltip), that clears what the info line says (a result kept,
  dropped); `shown` as `secondary`'s. Pressed, it goes, and the focus it had moves to the action (else the footer's
  first button). Why: the thing the info line names and the control that drops it read as one; a focus left on a removed
  button is lost to the page's start.
- **No action** (`action` absent): a block that applies as it is edited (a settings well) keeps set defaults and its
  info only; Enter in its fields applies nothing. Why: a footer's reset and info are wanted where there is nothing to
  press.
- **`title`**: the action's tooltip while it can run (what it reads, the formats it takes).

## 2. Disabled, and why

- **At work** (its action's `busy`, or the block's own): marked and inert (action §5), the focus kept: Enter in a field
  started it, and the next Tab goes on from there. The `secondary` one works still, its own `reason` alone saying when
  it cannot. Why: Copy or Clear acts on what is there, not on the run; one that waits for the run says so.
- **A `reason`** (the action's): why it cannot run now, in its tooltip on hover and on keyboard focus (`data-tip`, the
  reason in place of `title`) and as its accessible description (`aria-describedby` a visually hidden node; ARIA's
  `aria-description` is not yet read everywhere); it is `aria-disabled`, not `disabled`, so it keeps the focus and the
  pointer, and a press or Enter does nothing. Never greyed without one. Why: a disabled control a person cannot reach
  cannot tell them what to do next; a native disabled button takes no focus and, in some browsers, no hover.
