# Lane PARTS, stage 2: the stage's card, idle chrome, line, panes and tools, and the sideways reorder

**Model**: strong. **Base**: the integration branch with stage 1 merged. Nothing else in `packages/ui` beside you.

**Read first**: `drafts/stage.md` (agreed: its rules are the design; its questions answered as recommended), the mocks
(`Design/Mocks/Stage` in Storybook, `packages/ui/src/_stories/design/mocks/`): play each; `packages/ui/AGENTS.md`; the
`_spec/` of stage, shell, status, styles, commands and context-menu; the toolbar's `caption`, `badge` and `face`.

**Items**, a commit each:

1. **N45** `reorderRows` with `axis: 'x'`: the gesture, the marks, the scroll past the list's ends on both axes, Escape,
   Alt and an arrow; the item moved keeps the focus.
2. **N42** the line: a tool's menu, its icon alone with the choice as a badge by default, in words with a `caption`;
   folded, its submenu; the subject's empty form; the chip after the subject.
3. **N44** the tool contract: `down(press, mode)` and what it claims, generic over what a press hits; Space, Escape, the
   slop. Struct\*'s tools by clicks stay as they are; say what taking the contract would need there.
4. **N40** the card, the last item of the lead: its bounds, the body's wrap and scroll, Fold and Close, folded at first
   when compact.
5. **N41** `StageModel.idle` for the whole chrome, what ends it, what stays in its place. The line's `idleHideMs` becomes
   it.
6. **N43** the pane's label on a stage of the shell's region: its menu, a double click to fill the area and back; one
   toolbar, the active pane's. No grid of the stage's own.

The draft was reviewed by a fresh agent after the mocks were made: where they differ, the draft holds. Prove in a real
browser that a claimed press turns no Mol\* camera, by mouse and by emulated touch; that Tab lands in the chrome while it
is idle; that Escape in a reorder inside the card leaves the card open.

**The look is the mocks'**: every block over the stage is the line's block (36 high, buttons 28, one pad, edge, radius and
shadow), no block in a block, no edge or shadow cut, an icon-only button square with its badge inside it. Measure it in
the browser tier (the tops, heights and edges of the blocks beside each other), and look at each story light, dark and
narrow, magnified, before you call it done. Space's pan, Escape in mid drag, the scroll past a strip's ends and the
linked panes were not driven in the mocks: drive them.

Each item with its quick tests, a story of the built thing and its `_spec/` rule, in invariant words; its mock deleted in
the same commit, the folder with the last one. Every composer (`packages/struct`, `packages/seq`, `apps/`) found by a
search, and what changes there named.

**How, where, checks, stop**: as in [parts.md](parts.md).

**Report** (under 500 words): commits; each item with its proof and its failure on the parent; what you measured and
looked at; checks with exit codes; consumers whose behaviour changed; where the built thing differs from its mock or the
draft, with why; what you left out; followups.
