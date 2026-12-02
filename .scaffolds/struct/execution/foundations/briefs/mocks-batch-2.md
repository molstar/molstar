# Brief: mocks, batch 2 (nine lanes)

Model: Sonnet (fast). Base: the working tree of `struct-viewer` (shared checkout). One lane per mock folder, all at
once; never touch another lane's folder, `support/`, the drafts or `packages/ui`. Do not stage or commit.

## Read first, in order

1. [mocks-rules.md](mocks-rules.md) (binding): a mock is a **reference, not the source of truth**; `@molstar/ui`'s
   components only; never invent a field, setting or control the drafts do not name (write the `question:` and draw
   the least); the Proof (the grep, the Visual checks, the alignment sweep).
2. The visual language, `../drafts/visual-language.md` (all of B1 to B11), above all: a strip of words gets no caption;
   `.msui-block` for any block that pads nothing (a strip, a caption, a plot, a preview); a state never moves the
   controls; a finished action is a toast (the stage's `StatusLine` over a `StatusModel`), in place only what the
   person must act on; a row is a thing, an action is a button (its explanation in the tooltip); actions in a section's
   well `footer`.
3. `../drafts/ux-principles.md` §3: a button for a family of commands opens the command menu (centred, a modal,
   `@molstar/ui`'s `CommandMenu`) filtered to its group; every view is reachable from what it shows.
4. [mocks-batch-1.md](mocks-batch-1.md)'s "Where and how" (folders, `mock()`, `MockFrame` with its banner and notes,
   the fake plugin, `plugin.register` for stand-in commands named as `commands.md` names them), and one batch 1 mock as
   a pattern: `packages/struct/storybook/src/_stories/mocks/Scene/` (a view in a `ViewFrame`, wells, the toolbar, the
   command menu opened at a group) and `mocks/Export/` (a stage with its `StatusLine`).
5. Your drafts below (`../drafts/`), and the author's words in `.scaffolds/struct/sources/author/README.md` from
   "Mocks, batch 1" on.

## The nine lanes

Folder `packages/struct/storybook/src/_stories/mocks/<Name>/`, title `Viewer/Design/Mocks/<Name>/<Story>`.

1. **Home** (views.md Home; formats.md: drop, URL parameters; F-HOME-\*): the glass wordmark heading; Open an entry
   (source and id, the sentence form, the error under it with its hint), files and drop (the drop overlay over the
   whole shell, a format only an extension reads, a failed file), recent entries, the Session buttons (Open…, Save,
   Clear). Stories: Empty, Loaded, Drop over the shell, A failed load, Narrow.
2. **StateTree** (views.md State tree; scene-model.md; A1): the expert page: the engine's cells as a tree, a cell's
   form, an update that changes it (one undo step), a failed cell with its error and Retry, a cell an extension made.
   Stories: The page, A cell's form, Update, Failed cell, Long tree.
3. **Presets** (presets.md; views.md, the structure menu; ux-principles.md §3): Preset opens the command menu at the
   Preset group: groups, a painted thumbnail and description per preset, hover preview after the browse delay for a
   pure preset (none for a wrapped engine one), the mode (replace, keep mine, add) when the structure has the person's
   components, "Save look as preset". Stories: Browse, Hover preview, Wrapped preset, Keep mine, Save as preset.
4. **Snapshots** (views.md Snapshots and the Story card; **markdown.md**, all of it; F-SNAP-\*): the list (add, apply,
   rename, key, reorder, retake, remove with Restore), the editor (name, key, description in Markdown with a preview,
   show for), the Story card: `@molstar/ui`'s `Markdown` with a host built as markdown.md says: hover links lighting
   parts on a `link` channel (the fake canvas shows it), `#key` links, `color-swatch` and `color-palette` inline, an
   archive image, an unsafe `!cmd=` link shown as text naming its command, an unknown key as text; step and play, the
   transition scrubber, the audio bar in the card's footer. Stories: Empty, Eight snapshots, Editor, Story card,
   Unsafe and unknown links, Narrow.
5. **Settings** (views.md Settings and Canvas settings; canvas.md; persistence.md): the Settings page (search, wells
   per area, a changed value marked with its reset, "N changed" meta) and the canvas look (background, lighting,
   outline, occlusion, quality) as the Canvas card; preference vs session values told apart as the drafts say.
   Stories: Settings, Search, Canvas look, Changed values, Narrow.
6. **History** (views.md History and Log; reporting.md; F-HIST-\*): the undo list (current step, an undone tail, a
   step that cannot be undone, Restore of a removed list item), the log with its filters (problems, all), a task
   running with Cancel, a failed task's issue with its hint. Stories: History, After undo, Log, Problems, A running
   task.
7. **Help** (views.md Help; commands.md, keys): the keys by area with search, a conflict listed and its fix,
   remapping a key (press to record, Escape to cancel), the canvas bindings (mouse and touch), links that run commands.
   Stories: Keys, Search, A conflict, Remap, Canvas bindings.
8. **Sequence** (views.md Sequence band and Trajectory; the Seq\* integration in formats.md and interaction.md): the
   band on the stage (follow, Text and Tracks, a chain picker, highlight to and from the fake canvas, past the size
   gate whole chains light), and the trajectory row (frames, play, a scrubber, NMR models; on screen and folded).
   Stories: Band, Tracks, Big structure, Trajectory, NMR models.
9. **Volume** (views.md Volume controls; F-VOL-\*): iso levels (absolute and relative σ, a second level), the
   transfer function editor (`@molstar/ui`'s transfer-function and iso-level components), density streaming around
   the focus, a failed stream. Stories: Levels, Transfer function, Streaming, Failed stream, Narrow.

## Checks (your proof)

```sh
npx tsc -p packages/struct/storybook/tsconfig.json      # no errors in your folder
npx biome check packages/struct/storybook/src/_stories/mocks/<Name>
```

Plus mocks-rules.md's Proof: the grep lines, the Visual checks one line each, the alignment sweep over your stories
(empty), and in the browser (Storybook at http://localhost:6007, shared: open **one** tab of your own and close it
when done; never 6006): every story in light and dark, every control pressed and nothing above it moving.

## Report

The stories and what each shows; every `gap:` and `question:` line verbatim; the check outputs; what you did not check.
