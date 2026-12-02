# Lane MDLINKS: MolViewSpec's button links in the markdown

**Model**: fast. **Base**: the head the launch names, in the worktree the orchestrator made. Branch `struct/mdlinks`.

**Why**: the author (2026-11-26): "the markdown parser doesn't interpret these links correctly, in the MVS stories
example, they resolve." `[[⏵ Play Snapshots]](!play-snapshots)` shows as literal text in `Struct*/Viewer/MolViewSpec
stories/Animation`; the MVS stories example (`examples/mvs-stories`) renders it as a link that runs the command.

**Items**:
1. `@molstar/ui`'s `Markdown` (`components/markdown/`) renders `[[label]](!cmd)` as the example does (find how it
   parses it), as a button-styled link; `[label](!cmd)` unchanged. Tests in the component's `_test`.
2. The story's steps panel runs it through `followLink` (click only, origin `link`). Proof: Animation's four buttons
   run `snapshot.play-transition`, `play`, `stop`, `next`; a twin test; seen in the pane.
3. ui's markdown `_spec` and `markdown.md`'s link table say the button form.

**Checks**: the quick lane of the touched folders (the excludes), the type checks, lint, format, `no-design-citations`.
**Report** (under 200 words).
