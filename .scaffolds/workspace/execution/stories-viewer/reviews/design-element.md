# `<mvs-story>` (design.md §6), read before it is built (2026-12-25)

Read as somebody with a WordPress or course page, and as an agent with the README alone. **Tried**: jsDelivr's and unpkg's answers, a plain page in Chrome (`file:`), `judgeRead` with the embedded defaults. **By reading**: the draft, `view.tsx`, `reader.ts`, the styles. **Known, not tried**: WordPress, Moodle, React, Vue, iOS.

## The two lines do not work yet

1. **The bare address cannot split.** jsDelivr answers `/npm/<package>` itself, with no redirect, so `./chunks/x.js` of `/npm/@molstar/mvs-stories` is `/npm/@molstar/chunks/x.js`: 404, an empty page. (unpkg redirects.) An address without a version is also kept a week by browsers, and names chunks a newer release has not.
   The line to copy: the file's whole path at an exact version. If the bare one is to work, the file jsDelivr picks (`jsdelivr` in `package.json`) only imports that whole path.
2. **Many who would paste it may not.** WordPress takes `<script>` and unknown tags away from whoever lacks `unfiltered_html` (wordpress.com, a network's site admins); Moodle and Canvas clean them too. A script that comes by `innerHTML` never runs (tried). The first snippet for "a page you do not program" is the `iframe`; the element is for who owns the template. The README says so in its first lines.

## What fails without a word

| They write | What happens | Wanted |
|---|---|---|
| `<mvs-story src="…" />` | the slash is ignored: **the rest of the article becomes its children and is gone** (tried) | children are always shown, under the story (a slot): nothing vanishes; the console says "close the tag" |
| the script blocked (CSP, a 404, no `type="module"`, offline) | an empty inline element: nothing at all | the same slot: every snippet has `<a href="…">Open the story</a>` inside. It shows until the element is defined (tried), and serves readers without script, feeds and print |
| `el.story = {…}` before the class is there | an own property hides the setter: never read (tried) | read again and deleted at `connectedCallback`, each property |
| React 18, or 19 before the script came: `story={doc}` | an attribute `story="[object Object]"`; in 18 `onstory-step` is never heard either | that attribute answers with the reason; the README has the `ref` form |
| `file://` page, relative `src` | the policy lets it by, the browser refuses: "Failed to fetch" | "A page opened from the disk cannot read files: serve the folder, or set `story`" |
| relative `src` in a CMS | read beside the post's address, not the upload: 404 | the error names the whole address that was read |
| a story on another server without CORS | "Failed to fetch" | "… does not let other pages read it (CORS)" as the likely reason |
| `src` is the story's page, not its file | it is no MolViewSpec | "This is a web page, not a story file" |

A script before or after the tag, twice, or `async` is all right (a module waits, and upgrades). Under a strict CSP the README names what is needed: `script-src` the CDN, `connect-src` the story's and the structures' hosts, `img-src` `blob:` `data:`. Styles are a constructed sheet, which `style-src` does not stop.

## Whose reads

- `src` and `story` as `host`, the document's as `file`: right. **But "the page's own folder" is the wrong one.** For a page at `/lesson/1` and a story at `/data/story.mvsj`, `/data/a.cif` is refused on localhost, on any `http:` page ("outside the base folder") and on an intranet (tried). On public `https:` it is allowed, so it fails while somebody builds the page and works once it is online. The folder of the `src` the page named should be allowed too.
- For a `story` given as an object, relative addresses are the page's: say it. `src` is the page's word only while the page wrote it: the README warns not to fill it from the page's own address (then: the `iframe`).

## In an article

- **Size.** 480 px high is not enough in the two usual columns (reckoned from `styles.ts`, not seen): 645 px wide is "wide", so 340 px of text leave 305 for the scene; on a phone, 44% of 480 is a scene of 211 px. The draft's narrow one looks right because it sets 640 itself. Go over to the tall layout under about 760 px, and be 640 high there by default. An element is `display: inline` until defined: the snippet sets the height, or the article jumps.
- **Theme.** `auto` is the reader's system, not the page: a white article gets a dark box at night. Default `light`; `auto` for who asks.
- **Keys.** Only `←` `→` in an element. `view.tsx` also takes `↑` `↓` `Space` and the page keys, and never gives them back at the text's end, so a keyboard reader is stuck. What it takes must not go on: the page hears the key too, from `<mvs-story>` (tried), and a slide deck turns its slide.
- **Scroll and touch.** `mount` has the rule (the page's until a press, `pan-y` for a finger); `StoryView` is made with `createStructCanvas`, which has not. Take `mount`'s.
- **Styles.** Inherited text styles cross a shadow root and `.msui-root` resets them: good. `@property` in an adopted sheet does nothing there (tried): the edge fades of a scrolled text have no start value. Register them once with the document (`CSS.registerProperty`).
- **Full screen is missing**, and a story in a column wants it more than View.

## Several, gone and back, two versions

- **A canvas each has an end**: a browser keeps about 16 WebGL contexts, fewer on phones, and takes the oldest without asking. Say what happens: one far out of view lets go, and comes back at its step.
- Moved in one task it stays; removed and put back it reads again: at the step it was at. A new `src` while one is read: the last wins, and `story-load` is only for it. Not said in the design.
- Two versions: the first stays is right. The console names both versions and addresses.

## Seen when it fails

A 404 is said in the text's place with Try again: good, with the address (above). No WebGL: the text should still be told, the scene's place saying why; `view.tsx` calls all of it "could not be opened". `story-error` for each, once, with a list of codes in the README.

## Over-built, and what is left

| Goes | Why |
|---|---|
| `story-id` | `src` takes any address; the site that publishes gives the snippet |
| `next()`, `previous()`, `goTo()` | setting `step` is all three |
| the `step` attribute written as the reader goes | React and hydration own attributes; one set again to the same value does nothing. The attribute is where it starts, the property where it is |
| `plugin` | all of Struct\* becomes this package's API to keep. Who needs it has `mount` |
| `::part`, `-text-width`, `-background`, `-font` | each freezes the inside; `-accent` is enough until asked |
| types for Vue and JSX in a path of their own | four lines in the README, until asked |

**Left**: attributes `src`, `step`, `theme`, `tools`; properties `story`, `step`; events `story-load`, `story-step`, `story-error`; one CSS variable. `tools`: View and Export were asked for by the author; in a column they belong in one menu, with full screen beside it.
