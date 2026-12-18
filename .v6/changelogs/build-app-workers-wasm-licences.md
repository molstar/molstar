## Workspace and tooling

- App builds: a module worker (`molstar.workers` entry `{ "entry", "type": "module" }`, an ES module app's), an entry of
  the app's split build at its own name, its lazy imports chunks only it fetches; `molstar.copy`, a dependency's file
  (a library's `.wasm`) copied beside the app's entries at a stable name.
- App builds: a production build lists the third-party packages it bundles or copies, with their licence texts, in
  `THIRD-PARTY-LICENSES.txt` beside its entries.
- `pnpm check:workspace` runs after a type build alone (`npx tsc -b`): its checks read an image or style import as its
  URL, the file copied or not.
