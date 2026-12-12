# Draft: three corrections of shared parts

Folded into the designs named in the plan and the specs (status, section 2,, stage, the tooltip) when agreed.

## K1: a task's words shrink

The status line's task shows its label, then its words (`status/status-line.module.css:98–107`: the label keeps its
first word, the words never shrink). Narrow, the line's clip cuts the words mid-glyph. The words shrink after the
label's first word, ending in an ellipsis at a word's end; the whole text stays the tip's.

## K2: compact by the area beside a docked column

`StageModel.compact` is the stage element's width below `compactWidth` (`stage/stage-model.ts:217`, measured at
`stage.tsx:398–402`). A column docked over or beside the stage leaves less: the free rectangle (`ShellModel.free`) is
what the toolbar line and the corners lay out in. Under a shell the stage is compact by the free rectangle's width.

## K3: a tip's words spaced

`shownWords` (`components/tooltip/tooltip.ts:322–330`) concatenates an element's text nodes and its children's words
with no separator, so a label and its words in two spans read "labelwords" in the cut tip. Parts that touch are joined
by a space; text with its own whitespace as it is.
