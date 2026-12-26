# Stories viewer

A page that reads one published MolViewSpec story: the scene, its text beside it, step by step. Built on Struct\*, for
`molstar.org/stories-viewer/v2/`. The first viewer (`apps/mvs-stories`) stays at `v1/`; an address of it works here with
`v1` replaced by `v2`.

```html
<iframe
  src="https://molstar.org/stories-viewer/v2/?embed=1&story-url=https://example.org/kinase.mvsj"
  title="A kinase out of control"
  style="width: 100%; height: 480px; border: 0"
  allow="fullscreen; autoplay"
></iframe>
```

| Parameter           |                                                                                    |
| ------------------- | ---------------------------------------------------------------------------------- |
| `story-id`          | a story published by MolViewStories; wins over `story-url`                         |
| `story-url`         | any `.mvsj` or `.mvsx` on the web (a public `https:` address its server lets read) |
| `story-session-url` | the story's session, only where "Edit in MolViewStories" leads                     |
| `example`           | one of the page's own stories: `kinase`, `tata`, `motm1`, …                        |
| `theme`             | `light`, `dark`, `auto`, for this visit                                            |
| `embed`             | `1` in somebody's page: keeps no settings                                          |
| `#<key>`            | the step                                                                           |

`data-format` of the first viewer is read and ignored: the file's bytes say what it is.

**View** and **Export**, beside the menu: another background, illumination, shadows and outlines over the story, which
stays as it is; a picture, a video, a 3D model or the story's file.

Keys: `←` `→` a step, `↑` `↓` `Space` the text, `f` full screen.

The two elements and the script of the first viewer are not here: a page that uses them stays on `v1`. For a story in a
layout of your own, use `@molstar/struct-viewer/story`.

## Work on it

```sh
pnpm dev:apps -- stories-viewer
pnpm test:unit apps/stories-viewer
```

`pnpm deploy:local` puts it into `deploy/data/stories-viewer/v2/`. `pnpm deploy:remote` leaves it out until it is given
its flag: `pnpm deploy:remote -- --stories-v2`.

What it does by default where a story does not say (the background, pictures in the text, steps that go round) is in
`src/choices.ts`. In Storybook: `Struct*/Viewer/Stories viewer`.
