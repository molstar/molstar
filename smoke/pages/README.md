# Pages written for 5.x

The pages people already have, as their projects publish them, against the packed `molstar`: they load `molstar@latest`,
so the first 6.x release is what they get.

| File                          | From                                                                                             |
| ----------------------------- | ------------------------------------------------------------------------------------------------ |
| `mol-view-spec-viewer.html`   | `molstar/mol-view-spec`: `VIEWER_TEMPLATE` of `molviewspec/molviewspec/molstar_widgets.py`       |
| `mol-view-spec-stories.html`  | the same file's `STORIES_TEMPLATE`                                                               |
| `mol-view-spec-docs-<n>.html` | `molstar/mol-view-spec`: the pages of `docs/docs/mvs-molstar-extension/integration.md`, in order |
| `mol-view-stories.html`       | `molstar/mol-view-stories`: `Template` of `@mol-view-stories/lib/src/html-template.ts`           |
| `names-5.14.0.json`           | every name of the globals `molstar` and `mvsStories` of the published 5.14.0, three levels deep  |

The HTML is copied byte for byte and never edited or formatted; `check.mjs` fills the placeholders as the projects do.
Nothing is fetched: jsDelivr's addresses are answered from the packed files, the example files' and the entries' from
`examples/` and `data/examples/`; any other request fails the check.
