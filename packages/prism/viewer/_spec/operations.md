# Operations

Every operation of `DefaultPrismViewerSpec()` (the core and the built-in features, lazy ones loaded), written from
the code by `src/_test/operations-spec.test.ts` (`UPDATE_SPEC=1 pnpm test:unit packages/prism/viewer/src/_test/operations-spec.test.ts`).
Flags: `read` (no step), `view` (`history: false`), `no undo` (`undoable: false`), the agent's approval (`network`
with `addresses` or always asking), the modules it needs, a `surface` limit. Mol\*'s extensions list theirs in
their own packages (`@molstar/<name>-extension/prism-viewer`).

| Operation | Title | Flags | Params |
| --- | --- | --- | --- |
| `animation.get` | List the animations | read |  |
| `animation.play` | Play an animation | view; needs canvas | name, params |
| `animation.stop` | Stop the animation | view |  |
| `animation.wiggle` | Wiggle |  | mode, amplitude, type, speed, frequency, tumble, tumbleSpeed, tumbleFrequency |
| `annotations.apply` | Show what a structure carries | network (addresses) | annotation, structure |
| `annotations.list` | List what the structures carry | read | structure |
| `camera.frame` | Frame | view; needs canvas | target, structure, language, animate |
| `camera.get` | Describe the camera | read |  |
| `camera.orient` | Orient along the principal axes | view; needs canvas | structure, animate |
| `camera.reset` | Reset the camera | view; needs canvas | animate |
| `camera.reset-axes` | Align the view with the x, y and z axes | view; needs canvas | animate |
| `camera.set` | Set the camera | view; needs canvas | position, target, up, animate, distance, radius, sceneRadius, showsAll |
| `camera.zoom` | Zoom | view; needs canvas | factor, animate |
| `canvas.backend` | Switch the graphics backend | view; needs canvas | backend |
| `canvas.background` | Set the background | needs canvas | color |
| `canvas.camera` | Set the camera | needs canvas | mode, fov |
| `canvas.clipping` | Clip the scene | needs canvas | clip, far |
| `canvas.get` | Describe the canvas | read |  |
| `canvas.lighting` | Change the lighting | needs canvas | occlusion, shadow, outline, fog, illumination |
| `canvas.settings` | Change canvas settings | needs canvas; ui-only | section, values |
| `canvas.xr` | Enter or leave XR | view; needs canvas | on |
| `clipping.add` | Cut… |  | shape, target, node, everything, keepWhole, types, invert |
| `clipping.apply` | Cut representations or not |  | cut, tag, representation, representations, on |
| `clipping.clear` | Remove every cut | destructive |  |
| `clipping.keep` | Keep atoms whole |  | cut, tag, target |
| `clipping.list` | List the cuts | read |  |
| `clipping.release` | Cut atoms kept whole again |  | cut, tag |
| `clipping.remove` | Remove a cut | destructive | cut, tag |
| `clipping.settings` | Set how cuts cut |  | variant, solidSurface, fadeNormal, ghost, ghostColor, ghostOpacity, ghostEdgeOpacity, ghostResolution |
| `clipping.show` | Draw a cut in the scene, or not |  | cut, tag, on, options |
| `clipping.update` | Change a cut |  | cut, tag, shape, position, normal, rotation, twist, scale, invert |
| `component.add` | Add a component |  | target, label, representation, structure, language |
| `component.list` | List the components | read | structure |
| `component.modify` | Change what a component holds |  | component, target, mode, structure, language |
| `component.remove` | Remove a component | destructive | component, structure |
| `component.rename` | Rename a component |  | component, label, structure |
| `component.visibility` | Show or hide a component |  | component, visible, structure |
| `contents.get` | List the contents | read | structure |
| `contents.visibility` | Show or hide an entity or a chain |  | entity, chain, visible, structure |
| `export.image` | Export an image | view; no undo; needs canvas | size, transparent, crop, box, format, quality, headroom, axes, scale, name |
| `export.image-copy` | Copy an image | view; no undo; needs canvas, page | size, transparent, crop, box, format, quality, headroom, axes, scale |
| `export.preview` | Preview an image | view; no undo; needs canvas; ui-only | size, transparent, crop, box, format, quality, headroom, axes, scale, max |
| `export.viewport` | Export the viewport state | view; no undo; needs canvas | name |
| `focus.again` | Focus again | view | entry |
| `focus.clear` | Clear the focus | view |  |
| `focus.get` | Describe the focus | read |  |
| `focus.history` | List the recent foci | read |  |
| `focus.set` | Focus | view | target, structure, language |
| `highlight.clear` | Clear the highlight | view; ui-only |  |
| `highlight.mark` | Mark residue ranges | view; ui-only | owner, marks, structure, language, dimRest, focusSequence |
| `highlight.set` | Highlight | view; ui-only | target, structure, language, sequence |
| `highlight.unmark` | Clear an owner's marks | view; ui-only | owner |
| `history.list` | List the undoable steps | read |  |
| `history.redo` | Redo | view |  |
| `history.undo` | Undo | view |  |
| `history.undo-turn` | Undo the assistant's turn | view | turn, discardLater |
| `load.action` | Run a loading action | network (asks); ui-only | action, params |
| `load.data` | Load data | network (addresses) | url, data, file, format, binary, label, models, assembly |
| `load.entry` | Load an entry | network (addresses); needs network | source, id, assembly, preset |
| `load.files` | Open files | needs files | files, visuals |
| `load.mvs` | Load a MolViewSpec | destructive | url, data, file, format, keepCamera, append, keepCameraOrientation, snapshot, extensions |
| `load.snapshot` | Load a session (as session.open) | destructive | url, data, file, id, type |
| `load.svs` | Load a SeqViewSpec | network (asks) | url, data, file |
| `load.trajectory` | Load a trajectory | network (addresses); needs network | model, modelFormat, modelBinary, coordinates, coordinatesFormat, coordinatesBinary, boxes, preset |
| `load.url` | Load from a URL | network (addresses); needs network | url, format, binary, models, assembly |
| `load.viewport` | Load a viewport state | needs canvas | file, json |
| `load.volume` | Load a volume | network (addresses) | url, data, file, format, binary, isovalues, entryId, lazy |
| `look.get` | Read how representations are drawn | read | node |
| `look.reset` | Use the scene defaults again |  | node, keys |
| `look.set` | Set how representations are drawn |  | node, hydrogens, quality, ignoreLight, material, solidSurface, interior, animation, clip, interactions |
| `measure.angle` | Measure an angle |  | a, b, c, text, structure, language |
| `measure.dihedral` | Measure a dihedral angle |  | a, b, c, d, text, structure, language |
| `measure.distance` | Measure a distance |  | a, b, text, structure, language |
| `measure.label` | Add a label |  | a, text, structure, language |
| `measure.list` | Describe the measurements | read |  |
| `measure.options` | Set the measurement options |  | distanceUnitLabel, textColor |
| `measure.orientation` | Show the principal axes |  | target, structure, language |
| `measure.plane` | Show the best-fit plane |  | target, structure, language |
| `measure.remove` | Remove a measurement | destructive | measurement |
| `measure.visibility` | Show or hide a measurement |  | visible, measurement |
| `particles.color` | Color particles by… |  | theme, params, particles, representation, node |
| `particles.focus` | Focus the particles | view | particles |
| `particles.frame` | Show a particle frame | view | index, by, particles |
| `particles.list` | Describe the particles | read |  |
| `particles.play` | Play the particle frames | view; needs canvas | mode, seconds, particles |
| `particles.remove` | Remove particles | destructive | particles, representation, node |
| `particles.representation` | Show particles as… |  | type, params, particles |
| `particles.source` | Set how particles are read | agent-only | params, particles |
| `particles.stop` | Stop playing the particle frames | view |  |
| `particles.targets` | Set what the particles stand for | network (addresses) | file, source, target, particles |
| `particles.transform` | Move or rotate particles |  | translation, axis, angle, center, matrix, compose, particles |
| `particles.transform-reset` | Reset the particles’ transform |  | particles |
| `particles.unit-cell` | Show the particle unit cell |  | visible, color, opacity, particles |
| `particles.update` | Update a particle representation | ui-only | node, params |
| `particles.visibility` | Show or hide particles |  | visible, particles, representation, node |
| `representation.clipping` | Exclude from clipping |  | target, groups, structure, language |
| `representation.color` | Color |  | target, color, theme, structure, language |
| `representation.defaultPalette` | Set the default palette |  | palette |
| `representation.emissive` | Set emissive strength |  | target, strength, structure, language |
| `representation.layer-remove` | Remove a style layer |  | layer |
| `representation.layer-update` | Change a style layer |  | layer, value |
| `representation.layers` | List the style layers | read | structure |
| `representation.material` | Set material |  | material, component, structure |
| `representation.remove` | Remove a representation | destructive | component, type, all, structure, node |
| `representation.reset` | Reset a style layer |  | layer, structure |
| `representation.set` | Show a component as… |  | component, type, params, structure |
| `representation.size` | Set size |  | target, theme, factor, structure, language |
| `representation.transparency` | Set transparency |  | target, alpha, structure, language |
| `representation.update` | Update a representation | ui-only | node, params |
| `representation.visibility` | Show or hide a representation |  | node, visible |
| `select.all` | Select everything | view | structure |
| `select.around` | Select the surroundings | view | radius, asWholeResidues, structure |
| `select.clear` | Clear the selection | view |  |
| `select.expand` | Expand the selection | view | to, structure |
| `select.get` | Describe the selection | read | structure |
| `select.granularity` | Picking level | view | granularity |
| `select.invert` | Invert the selection | view | structure |
| `select.mode` | Selection mode | view | on |
| `select.set` | Select | view | target, mode, structure, language |
| `sequence.chains` | Choose the chains the sequence shows | agent-only | structure, chains, polymer, each |
| `sequence.colors` | Color the sequence's letters | agent-only | scheme |
| `sequence.follow` | Show the sequence of a structure | view; agent-only | structure |
| `sequence.get` | Describe the sequence view | read |  |
| `sequence.rail` | Set the tracks' rail | agent-only | navigator, height |
| `sequence.style` | Show the sequence as tracks or text | agent-only | style |
| `sequence.track.add` | Add a sequence track | agent-only | track, structure |
| `sequence.track.hide` | Hide a sequence track | agent-only | track, structure |
| `sequence.track.remove` | Remove a sequence track | agent-only | track, structure |
| `sequence.track.show` | Show a hidden sequence track | agent-only | track, structure |
| `session.clear` | Clear the session | destructive |  |
| `session.open` | Open a session | destructive | url, data, file, id, type |
| `session.remote.list` | List the remote states | read; network (addresses); needs network | server |
| `session.remote.open` | Open a remote state | destructive; needs network | entry, server |
| `session.remote.remove` | Remove a remote state | no undo; destructive; needs network | entry, server |
| `session.remote.upload` | Upload the state | view; no undo; upload; needs network | name, description, playOnLoad, server |
| `session.save` | Save the session | view; no undo | kind, name, record, options |
| `settings.get` | Read the settings | read | group |
| `settings.set` | Change settings | agent-only | group, values |
| `shape.focus` | Focus a shape | view | node |
| `shape.list` | List the shapes | read |  |
| `shape.remove` | Remove a shape | destructive | node |
| `shape.transform` | Move or rotate a shape |  | translation, axis, angle, center, matrix, compose, node |
| `shape.transform-reset` | Reset the shape’s transform |  | node |
| `shape.update` | Update a shape representation | ui-only | node, params |
| `shape.visibility` | Show or hide a shape |  | node, visible |
| `snapshot.add` | Add a snapshot | no undo | name, description, key, showFor, options |
| `snapshot.apply` | Apply a snapshot | no undo | entry |
| `snapshot.clear` | Remove all snapshots | no undo; destructive; agent-only |  |
| `snapshot.link` | Follow a link in a description | view; ui-only | href, event |
| `snapshot.list` | List the snapshots | read |  |
| `snapshot.move` | Move a snapshot | no undo; agent-only | entry, position |
| `snapshot.next` | Next snapshot | no undo |  |
| `snapshot.play` | Play the snapshots | view | delay |
| `snapshot.previous` | Previous snapshot | no undo |  |
| `snapshot.remove` | Remove a snapshot | no undo; destructive; agent-only | entry |
| `snapshot.replace` | Replace a snapshot with the current view | no undo; agent-only | entry, showFor, options |
| `snapshot.seek` | Show a frame of the snapshot's transition | view; agent-only | time |
| `snapshot.stop` | Stop playing the snapshots | view |  |
| `snapshot.transition` | Play the snapshot's transition | view; needs canvas; agent-only | play |
| `snapshot.update` | Edit a snapshot | no undo; agent-only | entry, name, description, key, showFor |
| `state.action` | Apply an action to a state cell | network (asks); agent-only | node, action, params |
| `state.apply` | Apply a transform | agent-only | node, transformer, params, tags |
| `state.get` | Read the state tree | read | node |
| `state.remove` | Remove state cells | destructive | node |
| `state.select` | Find state cells | read | node |
| `state.update` | Update state cells | agent-only | node, params |
| `state.visibility` | Show or hide state cells |  | node, visible |
| `structure.assembly` | Show an assembly |  | id, structure |
| `structure.bonds` | Choose where bonds come from |  | provider, params, structure |
| `structure.list` | Describe the scene | read |  |
| `structure.preset` | Apply a representation preset |  | preset, structure |
| `structure.remove` | Remove a structure | destructive | structure |
| `structure.symmetry` | Show symmetry or periodic images |  | kind, radius, cells, structure |
| `structure.transform` | Move or rotate a structure |  | translation, axis, angle, center, matrix, compose, structure |
| `structure.transform-reset` | Reset a structure’s transform |  | structure |
| `structure.unit-cell` | Show the unit cell |  | visible, color, opacity, structure |
| `structure.visibility` | Show or hide a structure |  | visible, structure |
| `styles.apply` | Apply a style |  | style |
| `superpose.atoms` | Superpose by atoms |  | language, targets |
| `superpose.chains` | Superpose by chains |  | language, targets, alignSequences, traceOnly |
| `superpose.db` | Superpose by UniProt (SIFTS) |  | structures, traceOnly |
| `superpose.ligands` | Superpose by ligands |  | language, targets |
| `superpose.list` | List the superpositions | read |  |
| `superpose.remove` | Remove a superposition |  | structure, all |
| `superpose.tm-align` | Superpose by TM-align |  | language, targets, traceOnly |
| `trajectory.frame` | Show a frame | view | structure, index, by |
| `trajectory.get` | Describe the trajectories | read |  |
| `trajectory.periodic` | Show the periodic box |  | structure, mode, center |
| `trajectory.play` | Play the frames | view; needs canvas | structure, mode, seconds |
| `trajectory.stop` | Stop playing the frames | view |  |
| `view.close` | Close the open panel and card | view; agent-only |  |
| `view.expand` | Expand the viewport | view | on |
| `view.fullscreen` | Fullscreen | view; needs page | on |
| `view.open` | Open a panel | view; agent-only | tab, card, section |
| `volume.isovalue` | Set the iso value |  | value, kind, volume, representation, node |
| `volume.list` | Describe the volumes | read |  |
| `volume.remove` | Remove a volume | destructive | volume, representation, node |
| `volume.representation` | Show a volume as… |  | type, params, volume |
| `volume.streaming` | Stream density for a structure | network (addresses); needs network | on, structure |
| `volume.streaming-view` | Set how streamed density shows | network (addresses); needs network | view, radius, detail, channels, structure |
| `volume.transform` | Move or rotate a volume |  | translation, axis, angle, center, matrix, compose, volume |
| `volume.transform-reset` | Reset the volume’s transform |  | volume |
| `volume.update` | Update a volume representation | ui-only | node, params |
| `volume.visibility` | Show or hide a volume |  | visible, volume, representation, node |
