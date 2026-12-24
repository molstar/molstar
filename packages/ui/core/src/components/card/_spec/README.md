# A floating card: the specification

`packages/ui/core/src/components/card/`: a card over what an app shows. Code comments cite its sections (`card §1`).

| File                | What                                                                                                                |
| ------------------- | ------------------------------------------------------------------------------------------------------------------- |
| `floating-card.tsx` | `FloatingCard`, `CardAt`, `CardLabels`; `cardSurface`, `cardHeader`, `cardTitle`, `cardRoom`, the classes it shares |

## 1. The card

- **`FloatingCard`**: a title (its region's name), Fold, Close (`onClose`; none, no Close), a body that wraps and
  scrolls where the room is short, an optional `footer` (a step's arrows). It needs no shell and no stage. Why the body
  scrolls: a caption is read whole.
- **One look with a window**: its edge, shadow, ground, header and title are the classes a window and a view's header
  take (`cardSurface`, `cardHeader`, `cardTitle`). A window is a card that is dragged (shell §3.4); a view over the
  content is one that holds a view (shell §2.1). Why shared, not alike: two sheets drifted apart.
- Folded it is its title alone. Until the person says, `startsFolded` decides (a small stage's `compact`); `folded` is a
  state the app may keep, so a card made anew for each step stays as it was left.
- **Fold is the app's choice**: with `folds={false}` it has none, and stays open. Why: a card that comes and goes with
  the pointer has nothing to fold.
- What scrolls is a Tab stop, what does not is none; another title is read from its start.

## 2. Where it lies

- With no `at`, where it is laid out (the last of a stage's lead, stage §2). Its width is a share of the nearest size
  container (40 %, 220 to 320 px), its height its content's or the room it is given.
- **`at`**: over the box it is in (its nearest positioned ancestor), in a room that lets the pointer through: a corner
  leaves the rest live; `center` dims what lies under it (`--msui-stage-over-dim`). `--msui-stage-edge` in, never past
  the box; `width` and `height` are px or CSS (a share of the room).
- **Its size and its room are its own**: both are declared on it (`--msui-card-*`, `--msui-over-*`), never inherited.
  Why: a view over the content is laid out by the same properties, and a card in it was offset twice and took its size.
- It does not float (popover §1): it is tied to no anchor, and clips with the box it is in. **A card that stays beside
  something** (a row, a button) is one in a `Floating`, which follows its anchor.

## 3. How it closes

- Its Close, or Escape with the focus in it, as a window (one layer of `dismissable`: a menu or a list open over it goes
  first). With the focus elsewhere Escape is the app's ladder's, which closes the card or not. Why: on a canvas, Escape
  ends the tool, not the caption.
- An app that puts the focus in it as it opens puts it on the card itself (`tabindex="-1"`), as the shell's layers do:
  no ring and no tip, and the next Enter presses nothing.
- Closed with the focus in it, the focus goes to `refocus(around)` (over a stage, `stageCanvas`), else the nearest
  around it that takes it: never to the page.
