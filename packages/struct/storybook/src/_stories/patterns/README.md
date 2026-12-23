# Component mocks: the patterns

One Storybook page per shared UI pattern (Struct\* › Viewer › Design › Patterns), built from `@molstar/ui` only, each
proving the rules it lists under it (one line per rule, citing its spec section). Every page shows the pattern in light
and dark side by side, at the default docked width (280) and, where it changes, the narrowest (180).

**A mock composes these; it never sets its own padding, gap or type.** A mock in `../mocks/` is reviewed against the
pattern it uses and rebuilt from it; where a mock needs a look no pattern has, that is a gap in `@molstar/ui`, not a
local style.

## The patterns

| Page         | Components                                                                                                                                                                                         | What it proves                                                                                                                                                                                                                                                                          |
| ------------ | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Panel        | `ViewFrame` (fill, holding a headless tree frame over the inspector's frame), `ViewToolbar`, `TextInput` (search), `Tree`, `Popover`, `CommandMenu`                                                | the view's order (styles §8.4); a fill view of frames pads nothing, each frame once (shell §3.1); the text and trailing columns (§8.2); a labelled first button and a search as the toolbar's own children; folds, eyes with `rowState`, "…", Loading…, Show all (tree §2); 280 and 180 |
| Inspector    | `ViewRow` `plain`, `Segmented` `lg` and words, `Swatches`, `ParamsForm` (mapped params, a group, units), `Expandable` + `ActionFooter`, `IsoLevelControl`, `ColorTile` + `Popover` + `ColorPicker` | B3's order: identity, facts, the quick section under captions, the full form, a section with its action; `.msui-block` for unlabelled blocks; a level's color tile opening the picker over the panel's column                                                                           |
| Rows         | `ViewRow` (icons, `plain`, `content` with `TimelineRow`, `role="option"`/`"checkbox"`), `reorderRows`, `ColorTile` mark, `ViewHeading`                                                             | the row's columns (styles §8.5); actions on hover vs state marks; the picked and hovered item; a fading name with the side tooltip; reorder marks, grips on hover; a checklist                                                                                                          |
| Media rows   | `ViewRow` `size` (`md`, `lg` with a picture), `Segmented` `sm` `iconOnly` in `ViewToolbar`, `reorderRows`                                                                                          | a list's compact and expanded views (styles §8.5): names on one column with and without pictures, the switch moving nothing, reorder in both; 280 and 180                                                                                                                               |
| Sections     | `ExpandableList`, `Expandable` (meta, `footer`), `ActionFooter`, `ParamsForm` (nested groups), `Segmented`/`Choices` words                                                                         | wells (B7), rhythm and fold that keeps its place (§8.3), neutral folds with "N changed" (B3), a strip of words without a caption (B1), `Choices` where the words do not fit as segments                                                                                                 |
| States       | `ViewEmpty`, `Loaded` + `SkeletonRows`, `ViewError`, `StatusModel` + `StatusLine`, `ViewFooter` + `ActionFooter`                                                                                   | empty, loading, an error in place, a finished action as a toast (B9), the controls above never moving                                                                                                                                                                                   |
| Command menu | the Panel's toolbar, `CommandMenu` at a group                                                                                                                                                      | a family's button opens the menu at its group, centred over the stage (commands §5)                                                                                                                                                                                                     |
| Popover      | `Popover` from a header action (covering the panel) and from a stage button (no column)                                                                                                            | a popover covers its column and pads as the view (styles §6, §8.2); without one, 280 to 340 px, its end on the button's                                                                                                                                                                 |

Files: `support.tsx` (the page: `pattern`, `Page`, `Docked`: a docked group's place, `View`: a `ViewFrame` in its own
shell), `data.ts` (fake data), `scene.tsx` (the scene, its tree and toolbar), `panel.tsx`, `inspector.tsx`,
`commands.ts`, a `*.stories.tsx` per page. Only `support.tsx`'s page chrome and the stage stand-ins set inline styles (a
place's size and surface); inside a `Docked` place only `@molstar/ui` draws.

## Reviewing a mock: the checklist

Open the mock's story and the pattern it uses side by side, in light and dark, at its width and at 180. Then, in the
story's iframe (`/iframe.html?id=…`), with transitions off where it says so
(`*, *::before, *::after { transition: none !important }`):

1. **The sweep**: the alignment sweep script (the design work's tools: an agent is given its path) pasted into a
   Storybook tab's console, then `await sweep('<the mock's story id prefix>', { wait: 1200 })`: an empty list. It checks
   steps 2, 3 and 4 for text, strips, row icons and plots; the rest are measured by script.
2. **The text column**: for each frame with a header, the column is the header's left plus its start padding (14 from
   the frame's edge). On it: the title, the toolbar's first icon (or a search field's text), every level-0 row's slot (a
   row at level _n_: 14 + 12 _n_), a plain row's text, captions, section titles, top-level form labels, every
   `.msui-block`'s content. Nothing left of it, nothing a few px right of it.
3. **The trailing column**: the header's last button's icon ends 18 from the frame's right edge. So do the rows' last
   action icons, the toolbar's last icon, sections' chevrons, the selects' chevrons (a select with a params button: the
   button's icon), an `ActionFooter`'s action text. Field boxes, units and a trailing mark's box end at 14.
4. **The rhythm**: a view's toolbar and the block under it (a list, a stack) are two units apart (8, styles §8.3), so a
   hovered or picked row never touches the control above it; the sweep checks it.
5. **The scrollbar**: every scroll viewport (`.msui-scroll-area-viewport`) of a frame ends on the frame's right edge (0
   px), its bar in the side padding; never a scroll inside a scroll.
6. **Nothing moves**: press every control in the body (strips, swatches, switches, selects, folds, params buttons, an
   empty state's or an error's action) and compare the rects of everything above it before and after: none moved. A fold
   pushes only what is below it.
7. **Actions on hover, states always**: with the pointer away and nothing focused, every row button without
   `data-row-state` has opacity 0, and so does every grip (`data-grip`) in a `.msui-reorder` list; every
   `data-row-state` button and every mark 1; with the focus in the row (or the pointer over it), all 1. Their place is
   kept (nothing moves when they show).
8. **Picked and hovered**: a picked row has the selected fill (`--msui-control-active`) and nothing else: no accent
   edge, no box; a hovered item row the hover step; a row of facts neither.
9. **Cut text**: a name is cut after a whole word, then "…", what trails it first; hovering it shows the side tooltip
   beside the panel, at the row's top and height. The UI's own labels are never cut (a strip whose words do not fit
   wraps: `Choices`).
10. **The lint-able subset** (styles §5, §8.5: what a view never sets itself): no raw `<input|select|textarea|button>`,
    no inline border, radius, background, shadow, outline, padding, margin, font or color on a control or row, no
    `--msui-accent`, no hex or rgb but data colors.
