# Plan: slice-7

The items are [checklist.md](checklist.md); the loop is slice-6's ([../slice-6/loop.md](../slice-6/loop.md)), one lane.

Work id `slice-7`. A key the input observer heard pressed is heard let go wherever it is let go (C11,
[sources](../../sources/README.md)). One small fix in `util/input/input-observer.ts`, beside Seq\*'s eighth slice in a
batch of small fixes to the shared packages.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `slice-1` to `slice-4` (closed) | `repr` | values, definitions, heads, writing at scale |
| `slice-5`, `slice-6` | outside `repr` | a Ritter sphere, bytes across realms, the wheel and the pinch; geometry to share |
| `slice-7` | outside `repr` | a held key let go wherever it is let go |

## The designs

None: the rule goes into `util/_spec/README.md` (Keys held and let go); no design file.

## C11: the rule

- The observer keeps the keys it heard pressed (the `keyDown`s it emitted), by `code` (a key's `key` changes with Shift
  between its press and its release: `r` down, `R` up).
- A keyup whose `code` is held is emitted on `keyUp` whatever its target and wherever the pointer is, and the key
  is let go. A keyup for a key not held keeps today's rule (on the body or the element, the pointer inside).
- The window's blur emits a `keyUp` for every held key (its `key` and `code` as pressed, the modifiers cleared, the last
  position, `preventDefault` a no-op), then lets them go.
- `setElement` and `dispose` keep the set (dispose clears it).

Why by what was pressed and not by target: the trackball starts a move on a keydown it heard and stops it on the keyup;
a keyup lost to a field leaves the move running, and no listener after the fact can tell which keys the observer holds.

## Done when

- `input-observer.test.ts` (quick, jsdom): a keydown on the element, its keyup on a field (Shift's `R` for `r`): one
  `keyUp`; a keyup on a field for a key never pressed on the element: none; a held key let go by the window's blur,
  once; each shown failing without the fix.
- `util/_spec/README.md` says the rule.

## Public API

None changed: `keyUp` gains events it lost before. Additive behaviour of a v5 API, not a break.

## Testing strategy

Quick, jsdom, in the existing `util/input/_test/input-observer.test.ts`.

## Out of scope

Keys emitted on `key` (a press's character): unchanged.
