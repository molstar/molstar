# Keys: scoped by a context the app names, one Escape ladder, the chord rules public

## Intent

One key can mean one thing while a part of the app is in effect and another elsewhere, without the app writing its
own dispatcher: Space plays one thing in one context and another in the next. Escape backs out one layer at a time in
one order the app declares. Every rule a host needs about chords (parsing one, what a text field keeps) is public, so
no app copies it.

## Precedents

- VS Code's `when` clauses and context keys: taken, a key's binding active by a context the app sets, the nearest
  first, Help listing a key once with each context's command; not taken, a boolean expression language (a context is
  a name the app turns on and off).
- Emacs's minor modes: taken, a mode's keymap over the global one while the mode is on; not taken, keymaps per buffer.
- Figma's Escape: taken, one layer per press (a field, a tool, a selection), never the camera.

## Decision

### K1. Contexts

- **A context is a name the app turns on** (`manager.contexts`: `enter(id): () => void`, `active: ReadonlyState<readonly
  string[]>`, the last entered first). A command's `context?: string` makes its key work only while that context is
  active, as `scope` does for an element (commands › 6.2).
- **Resolution** (one rule, extending commands › 6.2): among the commands on one key, element scopes nearest first,
  then contexts in the order entered (the last first), then global; the first that can run takes it; one that cannot
  run **yields** to the next (`yields: true` on the command), else it holds its rank: another command of its context
  that can run takes the key, none can and it is refused (a `blocked` outcome): a chord is taken, a plain key (an
  arrow, a letter) left, so the next rung hears it (commands › 6.1's rule). A scoped or global command always hands
  on, so `yields` concerns a context's commands only. The status says only what ran, never a yield. Why yield by default off: a context's key that silently runs the global one surprises; an app opts in
  per command.
- **Conflicts** (`keymap.conflicts`): two commands on one key in the same context; a context's key a global one has is
  a shadow, said under the conflicts, as a scoped one's is (commands › 6.4).
- **Help** lists a key once, with each context's command under it ("Space: Play · in Recording: Pause the
  recording"), the context's title the app's (`contextTitle(id)`). A context's command folds under a global row by the
  shared key only: its other keys keep their own row, and none of the global's other keys is implied in the context;
  a key no global command has is listed once, under the first context's command.

### K2. The Escape ladder

`escapeLadder(root, rungs)` (`commands/escape.ts`): the app declares rungs, each `{ id; active(): boolean; run():
void }`, in order; one Escape runs the first active rung and stops. The shell's overlay dismissal (shell › 4, the
dismissal rule) and a field's own Escape (`data-msui-escape`) stay first: the ladder hears only an Escape no overlay
took. The rungs are the app's (a draft, a tool, a view over the content, the selection); the shell gives one, the
`over` placement's (shell D4), which an app places in its order. `ladder.say` names the rung run for the status.
With the focus on the page (`body`), an Escape reaches only the shell the person last pressed or focused, never one
after a press or focus on the host page, and a rung marked `unfocused` hears it; a press on a part the app names
(`unfocused.leaves`, the shell's stage canvas) leaves it to the app. Why: a page's Escape is the host's, and of two
viewers only the one in use reacts.

**A text field keeps its editing chords** (K3's `fieldKeepsChord`): exactly undo, redo, select all, copy, cut and
paste (Mod+Y not on a Mac), no other modifier; a `<select>` keeps none.

### K3. The chord rules public

`parseChord(id): Chord` (the inverse of `chordId`, commands › 6.5) and `fieldKeepsChord(event): boolean` (a text field
keeps its editing chords: undo, redo, select all, copy, cut, paste) are exported from `commands/keys`; the keymap's
private copy is that function. Why: two apps had copies.

## Defaults

No context active; no command yields; Help shows the contexts' captions only when an app registers a context. Escape
with no rung active does nothing.

**Mock**: `Design/Mocks/Keys` (two contexts sharing Space and the arrows, a command that yields, Help's one row with
each context's command, an Escape ladder of three rungs shown as a list lighting the rung run). **Precedent**: VS
Code's keybindings view.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| a command's `yields` | off | a refused key says so | on per command |
| the ladder's rungs | none | the app's order | the app's list |

## Rejected alternatives

- **Contexts as DOM scopes** (a `data-msui-scope` on the app's root while a mode is on): a context is not a place; a
  key pressed over a panel must still mean the mode's.
- **A `when` expression language**: a name on and off covers the need; an expression is the app's own `when?(ctx)`.

## Consequences

- **Amends** commands › 6.2 (contexts in the resolution), › 6.4 (conflicts and shadows by context), › 6.6 (Help's rows),
  › 6.5 (`parseChord`), › 6.1 (`fieldKeepsChord`); shell › 4 (the ladder after the dismissal rule).
- **Struct\*'s viewer**: its `chordOfId` and `fieldKeepsChord` copies go; its Escape order is a ladder of its rungs.
- **Edge cases**: a context entered twice is active once and leaves at its last undo; a context left while its key is
  held changes nothing until the next keydown.
- **Performance**: the per-key index (commands › 6.1) keyed by context too; a keydown reads the active contexts once.

## Tensions

- **Which context wins** when two are active: the last entered. An app wanting another order enters them in it.

## Self-check

- Claim: a key's meaning follows the app's named contexts with one rule, and Help shows it.
- Negated: an app needs a key active in two contexts at once — one command with no context, or one per context.
- Inverse: leaving a context (the undo `enter` returns); built.

## In the specs

| Decision | Where |
|---|---|
| K1 contexts | commands › 6.2 Scopes |
| K2 the Escape ladder | shell/keyboard-and-labels › 4. Keyboard and accessibility |
| K3 the chord rules public | commands › 6.5 Chords |
