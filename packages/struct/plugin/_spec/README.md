# Struct\* plugin: the specification

`@molstar/struct-plugin`: the headless plugin over the Mol\* plugin engine (`PluginContext` of `@molstar/engine`). This
spec is the rules the code relies on and why; code comments cite its sections (`plugin › Settle`). The code is the truth
for how. Every section a design names has its heading here; a section its area has not built yet says whose it is.

## Files

The specification is split by area; every file's headings are the sections code and tests cite, by file and heading.

| File                                         | Holds                                                                                |
| -------------------------------------------- | ------------------------------------------------------------------------------------ |
| [architecture.md](architecture.md)           | The plugin, packages, ownership, composition, behaviors, lifecycle, engine, lifetime |
| [commands.md](commands.md)                   | Ports, models, values, commands, history, keys, targets                              |
| [reporting.md](reporting.md)                 | Reporting, the code catalog, errors, settle, performance, configuration, testing     |
| [scene.md](scene.md)                         | Scene, properties, selection, focus, measurements                                    |
| [tools.md](tools.md)                         | Tools, interaction                                                                   |
| [events-and-canvas.md](events-and-canvas.md) | Events, canvas                                                                       |
| [loading.md](loading.md)                     | Loading, sequence, volumes, effects, particles                                       |
| [session.md](session.md)                     | Session, presets, themes, markdown                                                   |
| [security.md](security.md)                   | Security, persistence, extensions                                                    |

## Where each section is

- The plugin: [architecture.md](architecture.md)
- Packages: [architecture.md](architecture.md)
- Ownership: [architecture.md](architecture.md)
- Composition: [architecture.md](architecture.md)
- Behaviors: [architecture.md](architecture.md)
- Lifecycle: [architecture.md](architecture.md)
- Engine: [architecture.md](architecture.md)
- Engine bridge: [architecture.md](architecture.md)
- Lifetime: [architecture.md](architecture.md)
- Ports: [commands.md](commands.md)
- Models: [commands.md](commands.md)
- Commands: [commands.md](commands.md)
- Values: [commands.md](commands.md)
- History: [commands.md](commands.md)
- Keys: [commands.md](commands.md)
- Targets: [commands.md](commands.md)
- Reporting: [reporting.md](reporting.md)
- Codes (the catalog): [reporting.md](reporting.md)
- Errors: [reporting.md](reporting.md)
- Settle: [reporting.md](reporting.md)
- Performance: [reporting.md](reporting.md)
- Configuration: [reporting.md](reporting.md)
- Testing: [reporting.md](reporting.md)
- Scene: [scene.md](scene.md)
- Properties: [scene.md](scene.md)
- Selection: [scene.md](scene.md)
- Focus: [scene.md](scene.md)
- Measurements: [scene.md](scene.md)
- Tools: [tools.md](tools.md)
- Interaction: [tools.md](tools.md)
- Events: [events-and-canvas.md](events-and-canvas.md)
- Canvas: [events-and-canvas.md](events-and-canvas.md)
- Loading: [loading.md](loading.md)
- Sequence: [loading.md](loading.md)
- Volumes: [loading.md](loading.md)
- Effects: [loading.md](loading.md)
- Particles: [loading.md](loading.md)
- Session: [session.md](session.md)
- Presets: [session.md](session.md)
- Themes: [session.md](session.md)
- Markdown: [session.md](session.md)
- Security: [security.md](security.md)
- Persistence: [security.md](security.md)
- Extensions: [security.md](security.md)
