# @molstar/seq-viewer

The viewer: it is composed from an explicit spec (registry entries, behaviors, bindings, configuration, ports), keeps
the interaction state in DOM-free models on `@molstar/core/reactive`, and draws the core's draw lists on a Canvas2D. It
imports `@molstar/seq-core`, `@molstar/core` and `@molstar/ui`.

This spec holds the contracts of what is built, each a rule and its reason; code comments cite its sections. A section
is added in the change that builds what it describes.

## The entry

- `ViewerLanguageVersion` is the core's `LanguageVersion`: the viewer draws the language its core reads.

## Files

The specification is split by area; every file's headings are the sections code and tests cite, by file and heading.

| File                                   | Holds                                                               |
| -------------------------------------- | ------------------------------------------------------------------- |
| [models.md](models.md)                 | The models, search                                                  |
| [composition.md](composition.md)       | Composition, ports, the Canvas2D backend                            |
| [behaviors.md](behaviors.md)           | Input, behaviors, bindings                                          |
| [commands.md](commands.md)             | Commands, legends, bridges, host and structure links, configuration |
| [mount-sequence.md](mount-sequence.md) | A sequence in one call                                              |

## Where each section is

- The entry: [README.md](README.md)
- Models: [models.md](models.md)
- Search: [models.md](models.md)
- Composition: [composition.md](composition.md)
- Ports: [composition.md](composition.md)
- Canvas2D backend: [composition.md](composition.md)
- Input: [behaviors.md](behaviors.md)
- Behaviors: [behaviors.md](behaviors.md)
- Bindings: [behaviors.md](behaviors.md)
- Commands: [commands.md](commands.md)
- Legends: [commands.md](commands.md)
- Bridges: [commands.md](commands.md)
- Host link: [commands.md](commands.md)
- Structure link: [commands.md](commands.md)
- Configuration: [commands.md](commands.md)
