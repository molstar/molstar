# The author's words

David Sehnal, 2026-11-24, starting the work (lightly condensed; the decisions are quoted).

## The request

A new module, Struct\*, under `packages/struct/` (package names `@molstar/struct-*`), next to Seq\* (`packages/seq`);
more submodules will follow. Its first is the viewer, a new implementation built from scratch on `@molstar/core`,
`@molstar/ui` and Seq\*, with some parts of `@molstar/engine`.

- "I would like to build new "plugin context" and rebuild most of the managers from molstar/plugin."
- "We should be able to load MolViewSpec and SeqViewSpec files (using the newer packages/seq)."
- "For the splash, use only the "glass" version present in package/ui."
- "For state management, use the commands and reactive models from packages/ui/core."
- "For now, no "agentic assistant support". We will still make everything "command-driven" though."
- "We should add apps/struct-viewer which will be the "Default composition" of the viewer."
- "We should still use the "spec composition", be able to compose a minimal plugin for users that want it."
- "The whole plugin should work headlessly with UI being a thin layer. If people want, they should be able to have their
  own custom UI easily. But our default one should be really good."
- Feature parity with the current new-UI viewer, with its UI and UX improvements ("the nicer screenshot UI, the
  selection tab, etc."), but "do not cite [it] in the design docs etc, because we will be deleting [it], and the base
  packages/{sequences, ai} too".
- "All the extensions that provide [the current viewer's] code should get a new "struct viewer" UI instead. In general,
  the plugin should be composable."
- The scaffold first: "collecting features and creating Struct\* / Viewer / {UX Principles, Design} [...] UX principles
  that will apply to the viewer, and UI mocks for all the basic functionality, including the extensions we will support
  (we can drop the "Dynamic DB" example), and some "code mocks" for how we are going to compose the plugin spec, call
  commands/functions on it, etc. The storybook should be organised better too in general."
- "For the designs, be careful about "Edge cases" so we render things like the custom UI in commands or structure panel
  nicely."
- "After we agree on the design, ux principles, etc, we should figure out how to split the implementation into multiple
  slices."
- "Given a lot of code is already in packages/ui/core, i think the viewer should be relatively lean in general. We should
  also figure out if we should extend packages/ui/core with some new modules that will be useful for the struct viewer."

## Decisions

- **Packages** (as recommended): a headless `@molstar/struct-plugin` (the context, managers, commands, spec composition,
  MolViewSpec and SeqViewSpec loading; no DOM) and `@molstar/struct-viewer` (the default UI), in
  `packages/struct/{plugin,viewer}`; the default composition is `apps/struct-viewer`.
- **Scaffold**: `.scaffolds/struct/`, for the whole module (as recommended).
- **Sessions**: "how about new session format based on core/src/repr? and maybe at least partially compatible with the
  v5 version (translate on open)". v5 session files are not a format of the viewer; they are translated on open.
- **Classic plugin**: keep the state tree, transforms, Canvas3D and representations; rebuild the context, managers,
  behaviors' wiring, commands and layout (as recommended).
- **The engine, wrapped** (2026-11-24, on the MolViewSpec loader needing the full plugin context): "ok .. i am thinking
  for now, we wrap the basic plugincontext as a whole, but ignore most of its functinality." The plugin's context wraps
  the Mol\* plugin engine whole; what is rebuilt is the plugin's own layer over it (models, commands, events, the
  session), with the engine's parts replaced one by one later.
- **Storybook**: a top-level Struct\* group. "Struct › Viewer › Design ... with mocks being another subfolder? because
  there will be "non ui" design components too": `Struct*/Viewer/Design/` holds the design pages, `Design/Mocks/` the UI
  mocks.
- **Features are invariant**: "i would rather keep [the current viewer] out of sources like this as it will be deleted.
  basically i would like the features to be "invariant" descriptions." Features and edge cases are written as what the
  viewer does, never as what another implementation did.
- **Principles**: "keep in mind all the rules we have for testing, performance etc already in the principles."
- **Parametrized** (2026-11-24, on `settle()`'s fixed timeout): "should it get a parameter instead? in general, things
  should be parametrized."
- **Gate 0** (2026-11-25, on `execution/foundations/gate-0.md`): "ok, go as recommended and we amend as needed once
  this actually runs. when in doubt, generally go with "configurable" route." Every item as recommended; where a
  recommendation picks one option among reasonable ones, the pick is the default of a configuration item, not the only
  way.
- **Events and rxjs** (2026-11-24, missing an event layer on the plugin): "a way for users to hook up to hover events
  etc. [...] should be using core/src/reactive. Actually, we should move packages/plugin to core/src/reactive as part of
  this."
- **Views** (2026-11-24, on several canvases): "can we generalize this so that the plugin supports multiple canvases out
  of the box? and perhaps just use 1 for now. i am torn about this... as it changes the data model a lot, and perhaps
  should wait till 7.0"; then, to a plural API now, one view in v6, a scene per view in 7.0: "Yes, plural API now".
- **Events and behaviors** (2026-11-24): "some of these (like hover) are naturally behaviors .. but maybe we should have
  both event and behavior/stateful version of these?"
- **Review 1's decisions** (2026-11-24, "Yes, as recommended", to the consolidated review's A1 to A5):
  - A1: the engine's state tree is the truth for the `data` level in v6; the session tree is its serialized form,
    written at save and read at open (refs mapped to `repr` ids at the edge); the plugin's own levels (selections, view,
    snapshots, looks it owns) are `repr`-native. A spike before slice 1 lists the non-JSON params.
  - A2: the engine moves off rxjs after the replaced viewer and its packages are deleted, in its own lane; until then
    one bridge file is the only rxjs in Struct\*.
  - A3: wrapped presets apply for real (one undo step, no hover preview), pure presets preview; the engine gains
    attaching a canvas after a load; highlight channels are a plugin concept, one mark in 3D in v6; the read policy
    wraps the asset manager's `resolve`, with the origin from the load's scope; tiled export is an engine change in the
    export slice; `@molstar/ui`'s `CommandManager` gains `run` and concurrent runs for view and read effects.
  - A4: panels dock; cards open in the panel's place; a stage pane beside the canvas for plots.
  - A5: a bounded selection history with a Restore toast, a drag threshold before a press is a click, Shift/Cmd+click
    selects in Interact mode, an atom context menu in both modes.
- **Mocks, batch 1** (2026-11-24, playing the first six mocks):
  - Stage pane: "actually i think these should either replace the rightmost panel or be floating."
  - "also missing the "state tree" and other parts of the ui (although i assume these would come later)"
  - "unstyled textbox ... should be careful about these. similar with other controls."
  - Export: "the export panel is wrong in general: the video/image toggle should be on top, as they both share the
    "viewport" ... so this will be specialized UI".
  - Selection: "[the earlier viewer] had a lot sleeker version: this was not just about the selection, but with how you
    manipulate them too. although your idea isn't wrong too ... just need to combine the "selections" with the actions
    on them".
  - "also careful about the "rounded border with things"" (a picked row drawn as a rounded box with an accent edge).
  - "as part of the ux principles, we should have a consistent and nice visual language too".
- **UX principles first** (2026-11-24, on the Scene mock's inspector: a stale title, a label on every row, the type
  strip touching the swatches, uneven gaps, a heavy accent box on the picked swatch, an accent fold heading, "(3 at
  default)"): "also i wonder if we need a "label" everywhere for example. and missing spacing etc. maybe we write the ux
  principles first before we continue with the mocks?" The visual language is drafted as Part B of the UX principles
  (`visual-language.md`) and reviewed before more mocks.
- **Visual language, review** (2026-11-24, on the Inspector example and the Density pair of the Visual language page):
  - "the ui itself could be a lot nicer .. e.g. the buttons for the repr should use bigger icons i think"
  - "consistent borders (squircles) on the swatches"
  - "its weird the spacefill options header moves when expanded"
  - "the density: broken already"
  - "also for the "structure options" .. i think showing the "default" params makes sense instead. because generally
    there will be a lot more options than number of available icons for each. the icons should be just for common ones"
  - Showing an earlier viewer's inspector: "this is what [the earlier viewer] did for the params. i like this better,
    but adapted to our new UI" (a caption naming the value over the type strip and the theme swatches, sliders with
    their values, then a select per choice with a params button).
  - "also the more compact toolbar was nice too in [the earlier viewer]. and the export animation tab etc"
  - "and missing auto-crop"
  - On the revised inspector: "the cartoon being there twice looks weird"
- **The `@molstar/ui` polish pass** (2026-11-24): "also i assume these really are just mocks and will be "nicer" in the
  final version? there is something "off" about the mocks"; then "yes, do the ui polish pass, even on the "expandable"
  panel wells etc", with a reference of a section as a well (header, form, a footer with a reset icon and the primary
  action). The reference screenshots are kept in `execution/foundations/references/` (`target-*`).
- **Batch 1 fixes, play** (2026-11-24):
  - On the Home panel: "do the small glass logo on the home screen".
  - "use Resolution instead of Size in the export card".
  - On the stage pane's tabs and plot: "this tab breaks the padding rules", "same in floating version", "also the tabs
    are too big here. maybe do a size pass on the structure icons too"; on the Selection well: "another broken padding".
  - On a switch that inserted a row above the form: "and moving the ui on the switch ... yuck ... like ..really?"
  - On the Scene panel, showing an earlier viewer's toolbar (Preset, Styles, search, a gear opening "Component options":
    hydrogens, visual quality, ignore light, solid surface, material style, clip objects, non-covalent interactions,
    interior, animation): "also scene should have presets and styles visible (which open the command menu; this is a
    general rule that many things should open the command menu), and also missing the "component options"".
  - Asked whether the selection bar's Color and Show as also open the command menu (rather than their own trays): "Yes,
    command menu".
  - On the Scene tree's extension rows (Confidence, PAE "Fetching from AlphaFold DB"): "also things like the PAE etc
    will need a way to navigate to them".
  - On the redrawn molecular icons: "yes, send cartoon back for another try" (the new cartoon read as two linked loops).
  - On the Selection well's "Change **Color**" caption over a Color | Transparency | Glow | Material strip: "also ...
    twice "color" ...".
  - On the Export card's Camera fold (position, target, up and field of view as number fields): "so the "camera" in
    export should actually be info about the camera, not setting it. maybe we should explicitly mark the mocks as basic
    reference, not source of truth. wdyt?"
  - On the Export card's "Copied to the clipboard" row: "should things like the "copy" notification be toasts actually?
    except for the case where it puts the inmage into the UI for user to copy manually where clipboard is disabled."
  - On Home's "Clear the session · Remove everything loaded" row: "this is bad UX too .. the action and description are
    almost same font, no separator etc .. i am sure there is a better pattern for this."
  - On the cartoon icon's third try (a ribbon that can read as an "M" at 12–16 px; a tilted helix offered): "Keep the
    ribbon".
  - On an anchored command menu (opening under its button, locked to its group): "i think it might end up being too
    small and we should keep it in the center, at least for now".
- **Batch 2, play** (2026-11-24):
  - On the Volume mock's Levels (facts as three rows, a Display well with a Show as select, an Isosurface well): "not
    very efficient use of space. should the "display as" get similar icons to what structure representation has?"
  - On Direct volume's transfer function: "missing the coloring options".
  - Asked whether a renamed snapshot key renames the `#old-key` links in other descriptions: "hmmm ... ok"; whether
    links in the editor's preview run on click: "no"; whether the Story card's header carries the step's title instead
    of "Story" over it: "yes title in header".
  - On the Home mock (Open…, Save and Clear buttons at the top; Open an entry with a bold "More options" sub-fold; Open
    files; Recent), showing an earlier viewer's Home (every load action as a folded well, its title and a muted
    description: Download Structure with Source, PDB Id(s), Provider ›, Options ›; Open Files; Download Density;
    Download File; Load Trajectory; Download; Load Genome 3D (G3D); Zenodo; Remote states): "why the separate "open" and
    "save" ... really? and clear only show when something is loaded? also really bad styling on the "more options" and
    in general we should show the actions that are already present".
  - On the snapshot editor (the Description field in the value column, three lines tall): "the description for the
    snapshot should be full width and taller by default?"
  - On the snapshot list: "we should be able to reorder the snapshots by dragging. there is a component for this in
    packages/ui/core"; "also the screenshot is optional for a snapshot".
  - "drop Recent from Home"; on the Settings and Export section headers: "the font sizing is off, should use smaller
    font".
  - On Home's MolViewSpec and SeqViewSpec wells: "mol/seqviewspec should be registered for "open file", maybe download
    too, instead."
  - On the State tree: "still too big offset in the state tree per level (compred to current version)"; "also likely
    don't need the raw id of the transform in the tree?"
  - On the Volume levels: "should have quick way to change the uniform color"; "the ui doesn't really work well with
    multiple surfaces as you created it".
  - On the Sequence mock's Scene view (a reduced list and a plain form): "the "scene" tab doesn't really make sense like
    this. the way prism solved this was different and i am not sure we are improving on this. still ok it's called
    "Scene" now instead of "structure"".
  - On the band's head: "with how seqviewspec works, we could show complexes, and perhaps should have the sequence
    section in scene instead for these controls to keep the view as clean as possible?"
  - On the tree: "the tree component is missing animations (both on the chevrons and rows)"; then "the current animation
    looks really bad, with skeletons blinking in weirdly etc... should be a lot better. but i think we talked about
    adding a tree component to packages/ui/core?"; on the Volume: "i am again missing the full params. and different volume
    should just be different nodes in the scene tree. basically it should behave similarly to how it does in prism
    already."
  - "snapshots should get controls only on hover. in general, controls should appear only on hover, except when they
    indicate state (e.g. hidden representation)"; "and there should be "retake snapshot" button too to replace the
    current snapshot with a new state".
  - On the Scene panel: "the alignment of the preset button and the "settings" in top right is broken"; "also we should
    position the panels so that the scrollbars appear in the "empty space"."; on the trajectory row: "bad UI clipping
    for the trajectory."
  - On the selection bar's Color: "one (or few) exception to the rule of bringing up the command menu. instead the
    button should navigate to the selection tab and expand the appropriate panel?"
  - On the inline load error in Home: "the errors should appear in the notification area consistently instead, wdyt?"
  - On the inspector: "the spacing for the inspector is off here."; on Home: "also don't need the "nothing loaded" in the
    main view"; "do you think we should add "component mocks" and make sure they follow our design principles, have good
    spacing etc... you know all these UX rules, so you should apply them?"
  - "also move errors to the notification area"; "and "volume slice" should get controls to select the axis and a slider
    for the axis position."
  - On the patterns' questions: a caption at 180, "No wrapping at 180: keep the strip in place"; sliders in wells, "this
    depends on the width of the well i guess? i think this is now wrong ... with just the text value without a slider";
    `Choices` for long words at 180, "ok"; "also only show drag grips on hover too?".
  - On the Inspector pattern's Detail strip: "detail maybe we don't need to spend space on. and in general, this is just
    a "pattern", same for the volumes. basically: custom often used controls up, detailed below."
  - On the Uniform swatch: "the "uniform" color should likely get a color picker popup when clicked? so it can be
    adjusted in place?"
  - Asked whether a snapshot row without a picture keeps an empty slot so the names line up, or no slot, and told that
    at 16 px the thumbnails are too small to read: "maybe we have two views of the snapshots? "compact" and "expanded"
    that show bigger thumbnail where available?"
  - On the file-size notes for two mock files over 800 lines: "we don't need to split mocks."
  - On the panels docked on the left in many mocks: "they should be on the right as prescribed by the packages/ui/core
    shell"; on the Scene and Volume panels drawing no edge: "this is because these panels would be nested in the shell,
    no?"
  - "i suggest we add mocks for two extensions... say modelarchive and alphafolddb's PAE plots and the command-language
    one to get the basic pattern, and then we can promote the designs and write the slice plans?"
  - "yes, make all mocks use Docked"; on the Console's strip touching the first row: "also spacing issue in the
    extension. another violation of ux rules we should have."
  - On the PAE pane: "the pae UI should show the diagonal, X button (maybe?) to close and have ability to resize the
    box."; "and the icon to open the extension panel/etc should be better? maybe the one on the right?" (`panel-right`
    over the gauge).
  - On the Console's composer: "switching to the multiline version of the script loses focus, and the run button
    position is bad".
  - On "Settings · Preferences" and "Canvas settings · In the session": "are these just temp labels to mark the mocks? in
    general we should not show duplicate/unnecessary information like this".
  - On a label provider returning plain text: "label provides should support inline html as well (with save parser), and
    "mutliline" rendered as markdown. or at least that's how it works currently and i think we should keep that. or
    maybe be explicit about it in LabelLine what format it is?"
  - "also i don't see anything about the "particles" support in the mocks."
  - On v5's `runTask`: "yes add runTask."; on the slicing plan: "can we batch things more effectively?"
  - On lanes at once for the slices: "Three at once".
  - On the eight particle questions: "As recommended".
  - Slice-0 Gate 0: "about freezing the API .. the high level shape yes, small amendments are ok as needs arise. if we made a mistake in the composition, will have to revisit that. rest ok as recommended, start the loop."
  - On the NAMES sheet: "As recommended".
