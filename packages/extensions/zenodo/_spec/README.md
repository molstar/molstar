# Zenodo: the Struct\* entries

`@molstar/zenodo-extension`'s Struct\* entries: v5's Zenodo Import, a record's files loaded through the plugin's own
loads. The v5 (`index.ts`, `ui.tsx`) and Prism (`prism-viewer*.ts*`) entries stay as they are. This spec is for the
Struct\* code (`src/struct-plugin.ts`, `src/struct-viewer.tsx`, `src/struct/`); code comments cite its sections.

## Plugin part

- **Lazy** (plugin › Extensions › Lazy): the stub declares `zenodo.list` (a read) and `zenodo.load` (a step); the
  loaded part is `src/struct/plugin.ts`.
- **`zenodo.list { record }`**: an id, a DOI (`10.5281/zenodo.<id>`) or a link to the record (v5's takes the id); the
  record read from Zenodo's records API through the run's asset manager (the read policy judges it); each file said
  readable as what (v5's `createImportParams`, by the plugin's formats, `models.formats`: a structure, also a
  trajectory's topology; a topology; coordinates; a volume; a ZIP) with its format. "Zenodo has no record <id>", "<text>
  is not a Zenodo record" otherwise; "lists no files" said in the message.
- **`zenodo.load`**: one of the files (a structure, a volume, a ZIP, or a trajectory's topology and coordinates), loaded
  by the plugin's own load (`data.load-url`, `data.load-volume`, `data.load-trajectory`: v5's `DownloadStructure`,
  `DownloadDensity`, `DownloadFile` and `LoadTrajectory`), in a group of the run: its origin, its read scope, one step.

## Viewer part

- **Home's import section** "Zenodo Import" (viewer › Places, `home-import`), its view a chunk (`section.tsx`) over a
  DOM-free model (`section-model.ts`, v5's `ZenodoImportUI` as states): the record's form (v5's "Zenodo ID.") with Load
  Record (Enter runs it), then the record's line with its title quoted as text (EC-229) and Clear, then v5's import
  form (Type: Structure, Trajectory with Topology and Coordinates, Volume, Compressed; each its files, `name (size)`)
  with Import File, or "No supported files". Every action is a command run as the person's; a failure is the status
  line's.
- **Not yet** (the design's richer section): file rows with Load each, a pair picker; v5's form is kept as it was.
