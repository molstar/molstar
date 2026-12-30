# @molstar/mvs-stories

A [MolViewSpec](https://molstar.org/mol-view-spec/) story in a web page: the scene in 3D, its text, its steps.

**A page you do not program** (WordPress, Moodle, Canvas: they take `<script>` and unknown tags out): an `iframe`.

```html
<iframe src="https://molstar.org/stories-viewer/v2/?embed=1&story-url=https%3A%2F%2Fexample.org%2Fstory.mvsj"
  style="width: 100%; height: 480px; border: 0" allow="fullscreen" title="How retinoic acid is held"></iframe>
```

`story-url` is the story's address, encoded (`encodeURIComponent`), on `https:`, from a server that lets other pages
read it (CORS).

**A page of your own**: one tag. Copy it with the closing tag.

```html
<script type="module" src="https://cdn.jsdelivr.net/npm/@molstar/mvs-stories@6.0.0-dev.1/build/mvs-story.js"></script>

<mvs-story src="story.mvsj" style="display: block; height: 480px">
  <a href="story.mvsj">Open the story</a>
</mvs-story>
```

- **`<mvs-story … />` is not a tag of HTML**: the slash is ignored, the rest of the page is then inside it and is gone
  once the story shows. Write `</mvs-story>`.
- **What is inside** is for who has no script, for feeds and for print: a link. It stands until the story shows, and
  again if the story cannot be opened or is taken away.
- **Write the exact version**, as above. The bare address (`…/npm/@molstar/mvs-stories`) works too, and is the newest
  one: for trying it out.
- **The height** in the tag keeps the page from moving as the script comes. Without one it is 480 px, and 640 px where
  it is narrower than 760 px, since the text is then under the scene.

From npm: `npm install @molstar/mvs-stories`, then `import '@molstar/mvs-stories'`.

## All there is

| Attribute |                                                                                                                                     |
| --------- | ----------------------------------------------------------------------------------------------------------------------------------- |
| `src`     | the story's address, `.mvsj`, `.mvsx`, or a session of the viewer with snapshots (`.molsx`, `.molsj`); a relative one is the page's |
| `step`    | the key of the step it starts at; set later, it goes there                                                                          |
| `theme`   | `light` or `dark`. Without it: by the color of the text around it, so a dark page has a dark story                                  |
| `tools`   | `none`: without View and Export                                                                                                     |

| Property |                                                                                                                                                       |
| -------- | ----------------------------------------------------------------------------------------------------------------------------------------------------- |
| `story`  | a story made in the page, in place of `src`: a document as an object or its text, or the bytes of an `.mvsx`. Relative addresses in it are the page's |
| `step`   | the key of the step shown; set it to go to another                                                                                                    |

| Event         | `event.detail`                                                   |
| ------------- | ---------------------------------------------------------------- |
| `story-load`  | `title`, `count`: it is there                                    |
| `story-step`  | `key`, `title`, `index`, `count`: a step is shown, the first too |
| `story-error` | `code`, `message`                                                |

| `code`   |                                                                                      |
| -------- | ------------------------------------------------------------------------------------ |
| `story`  | none is shown; the message has the whole address that was read and the likely reason |
| `scene`  | something of a step is missing, or the step could not be shown; the rest is there    |
| `canvas` | this browser draws no 3D; the text and the steps are told                            |

Events do not bubble. One CSS variable: `--mvs-story-accent`, the color of its buttons and links. The text has the
page's own font.

```html
<mvs-story id="story" src="story.mvsj" style="display: block; height: 480px"><a href="story.mvsj">Open the story</a></mvs-story>
<button id="pocket">Show me the pocket</button>
<script type="module">
  const story = document.getElementById('story');
  document.getElementById('pocket').onclick = () => { story.step = 'pocket'; };
  story.addEventListener('story-step', (e) => console.log(e.detail.index + 1, 'of', e.detail.count));
</script>
```

## Its manners in a page

- The code and the story load as it comes near the window. One more than two screens away lets its canvas go (a browser
  has few) and is at its step when it is back.
- The wheel and a finger scroll the page until a press in the scene. `←` and `→` are its own only with the focus in it.
  No sound before a press.

## What it may read

`src` and `story` are the page's word: any address that the page itself could read, localhost too. **Do not fill `src`
from the page's own address** (`?story=…`): then anybody's link chooses it; use the `iframe`. What a story names is its
author's word: public `https:` addresses, and the files in the folder of `src` or of the page.

- **`src` on another server** needs CORS there. **A page opened from the disk** (`file://`) cannot read files, nor load
  a module: `npx @molstar/app-cli pack my.mvsj -o my-story` makes a page that opens from it, with the story's files in
  it. Or serve its folder.
- **`build/mvs-story.global.js`** is the element as one plain script, for a page that has to be such a file;
  `build/mvs-story.light.global.js` the same without particles and WebGPU, 0.4 MB less.
- **A strict Content-Security-Policy** needs: `script-src https://cdn.jsdelivr.net`; `connect-src` the hosts of the
  story and of its structures; `img-src` and `media-src` `blob:` `data:` and the hosts of its pictures and sounds.

## In a framework

No wrapper is needed. **React 19**: `<mvs-story story={doc} onstory-step={(e) => …} />` (JSX closes it), with the import
above the first use. **React 18** makes an attribute of an object, and does not hear these events: use a `ref`.

```tsx
const ref = useRef<MvsStoryElement>(null);
useEffect(() => { ref.current!.story = doc; }, [doc]);
return <mvs-story ref={ref} />;
```

Its types for JSX:

```ts
import type { MvsStoryAttributes, MvsStoryElement, MvsStoryHandlers } from '@molstar/mvs-stories';
declare module 'react' {
  namespace JSX {
    interface IntrinsicElements {
      'mvs-story': React.DetailedHTMLProps<React.HTMLAttributes<MvsStoryElement>, MvsStoryElement> &
        MvsStoryAttributes & MvsStoryHandlers & { story?: MvsStoryElement['story'] };
    }
  }
}
```

**Vue**: `compilerOptions.isCustomElement: (tag) => tag === 'mvs-story'`, then `:story.prop="doc"` and
`@story-step="…"`.

## Something else

One scene with no text: `mount(element, document)` of [`molstar`](https://www.npmjs.com/package/molstar). A page's own
layout of a story: the parts in `@molstar/struct-viewer/story`. Writing a story: `@molstar/mvs-builder`. The other
entries of this package (`./view`, `./testing`) are for our own page, and change without notice.
