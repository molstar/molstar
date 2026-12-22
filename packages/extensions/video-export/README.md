# @molstar/video-export-extension

Mol* extension that renders an animation frame by frame and encodes it as a video

Renders an animation frame by frame and encodes it as a video file, with a WebCodecs encoder and an H.264 WASM one.
Entries: `@molstar/video-export-extension` for the classic plugin, `/ui`, and `/struct-plugin`, `/struct-viewer` for
Struct*.

## Install

For the classic plugin:

```sh
npm install @molstar/video-export-extension@dev @molstar/core@dev @molstar/graphics@dev @molstar/engine@dev @molstar/engine-headless@dev @molstar/plugin-ui-v5@dev
```

The packages an entry uses are peers: install them at the same version, so the app has one copy of each. All but
`@molstar/core` are optional, as each entry needs its own:

| Entry                                | Packages                                                                                                |
| ------------------------------------ | ------------------------------------------------------------------------------------------------------- |
| `/frames`, `/backend`, `/backends/*` | `@molstar/core`                                                                                         |
| `.`, `/ui`, `/controls`, `/encoder`  | `@molstar/core`, `@molstar/graphics`, `@molstar/engine`, `@molstar/plugin-ui-v5`                        |
| `/headless`                          | those and `@molstar/engine-headless`                                                                    |
| `/struct-plugin`, `/struct-viewer`   | `@molstar/core`, `@molstar/graphics`, `@molstar/struct-plugin`, `@molstar/struct-viewer`, `@molstar/ui` |

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/video-export>
- Licence: MIT
