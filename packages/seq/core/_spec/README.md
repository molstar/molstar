# @molstar/seq-core

The SeqViewSpec language and everything that runs on it without a DOM: the language description and builder, the
coordinate model and maps, the source protocol and the data store, queries, the resolve passes, draw lists, and the SVG
and recording backends. It imports `@molstar/core` and an allowlist of other Mol\* entries, each with its reason.

This spec holds the contracts of what is built, each a rule and its reason; code comments cite its sections. A section
is added in the change that builds what it describes.

- **Entries carry what their readers need, no more**: an entry a reader imports (`lang`, `resolve`, `query`) holds no
  module only an editor or a viewer needs; editing's checks are `lang/changes`. Why: the packages declare no
  `"sideEffects": false`, so a re-export keeps its module's top-level code, and reading a spec paid 26 kB for editing
  (the size targets, checked at each gate, guard it).
- **A restriction names its reason**: a rule here that refuses or limits (an issue code, "only", "never") says why.

## Files

The specification is split by area; every file's headings are the sections code and tests cite, by file and heading.

| File                                           | Holds                                                                                                        |
| ---------------------------------------------- | ------------------------------------------------------------------------------------------------------------ |
| [language.md](language.md)                     | Versions, the language description, the builder                                                              |
| [themes-and-queries.md](themes-and-queries.md) | Themes, the language issue codes, queries, addressing                                                        |
| [data.md](data.md)                             | The source protocol, names, tables, the seq format, readers, records, bigWig, intervals, the genome runtimes |
| [data-formats.md](data-formats.md)             | BED family, GFF3 and GTF, VCF, GenBank, mmCIF, archives                                                      |
| [store.md](store.md)                           | The data store, Seq io, the structure model                                                                  |
| [resolve.md](resolve.md)                       | The resolve passes, the overlay, the resolved view                                                           |
| [render.md](render.md)                         | Render: configuration, tokens, text, draw lists, the shared reduction, emphasis, shapes                      |
| [render-layer-types.md](render-layer-types.md) | Render: layer types, data, layer colors, numberings from a source                                            |
| [render-layout.md](render-layout.md)           | Render: section layouts, scroll, text layout, window, navigators, rings                                      |
| [render-tracks.md](render-tracks.md)           | Render: blocks, track layouts, headers, groups, heights, the grid layout                                     |
| [render-bridges.md](render-bridges.md)         | Render: bridges, a liftover, lanes and hits, the pairs, grid and matrix layers                               |
| [render-rows.md](render-rows.md)               | Render: the rows layer, logo, key, tooltips, the overlay sources, backends, export                           |
| [context.md](context.md)                       | Stories, search matchers, the context and its ports                                                          |

## Where each section is

- Versions: [language.md](language.md)
- Language: [language.md](language.md)
- Language builder: [language.md](language.md)
- Themes: [themes-and-queries.md](themes-and-queries.md)
- Issues: [themes-and-queries.md](themes-and-queries.md)
- Queries: [themes-and-queries.md](themes-and-queries.md)
- Addressing: [themes-and-queries.md](themes-and-queries.md)
- Data: [data.md](data.md), [data-formats.md](data-formats.md), [store.md](store.md)
- Seq io: [store.md](store.md)
- Structures: [store.md](store.md)
- Resolve: [resolve.md](resolve.md)
- Overlay: [resolve.md](resolve.md)
- Resolved view: [resolve.md](resolve.md)
- Render: [render.md](render.md), [render-layer-types.md](render-layer-types.md), [render-layout.md](render-layout.md),
  [render-tracks.md](render-tracks.md), [render-bridges.md](render-bridges.md), [render-rows.md](render-rows.md)
- Stories: [context.md](context.md)
- Search matchers: [context.md](context.md)
- Context: [context.md](context.md)
