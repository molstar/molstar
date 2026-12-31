---
title: Send a page, or put it on the web
description: 'A page that uses Mol*, packed with everything it needs: what to make for whom, where to put it, GitHub Pages step by step, and what others can then read.'
---

A page that works on your computer needs more than its own files: Mol\*, the structures it shows, and often a small
server that somebody started. `molstar-app` puts all of it into one package, which opens anywhere:

```sh
npx @molstar/app-cli pack my-app -o my-app.zip   # the page, Mol*, its data
npx @molstar/app-cli check my-app                # opened with no network: what is drawn, what is missing
npx @molstar/app-cli check my-app --press 'Show the pocket' --width 390   # after that button, on a phone
```

`check` takes the packed folder, unzipped, or the page before it is packed. The npm address answers once Mol\* 6 is
released. No page yet? `npx @molstar/app-cli new my-app` writes one to go on from, and Export › Web page in
[Struct\*](/docs/v6/viewers/struct/) makes one of the scene on your screen. What you get is a first version: open it,
press everything, change what is not right, and pack it again.

## What we would pick

| You want to                      | Pick                                                                                                                     | Why, and what to watch                                                                                              |
| -------------------------------- | ------------------------------------------------------------------------------------------------------------------------ | ------------------------------------------------------------------------------------------------------------------- |
| show it to one person            | the zip, sent                                                                                                            | Nothing to set up, not public. Write with it: "Unzip it first, then open `index.html`."                             |
| show a few people a link, today  | [Netlify Drop](https://app.netlify.com/drop)                                                                             | Drop the unzipped folder, get a link. Whoever has the link sees it. To keep it, make an account.                    |
| have a page for a class or a lab | [GitHub Pages](#github-pages-step-by-step)                                                                               | Free, every version kept, others can improve it. It is public.                                                      |
| reach students on a slow network | the zip, in the course system                                                                                            | Loaded once, then it needs no network. Try it on a computer of the classroom.                                       |
| go with a paper                  | GitHub Pages, and the zip on [Zenodo](https://help.zenodo.org/docs/deposit/manage-files/)                                | Links die, a DOI stays. Put the DOI on the page. Zenodo keeps the copy to download; it does not run it.             |
| show something not published yet | the zip, or GitLab [with access limited](https://docs.gitlab.com/user/project/pages/pages_access_control/)               | An address that nobody was told is still public. On your institution's GitLab, its administrator allows this first. |
| have many visitors               | [Cloudflare](https://developers.cloudflare.com/pages/get-started/direct-upload/), a package made with `--layout modules` | The first picture loads a third less. Cloudflare itself points new sites to Workers, which takes the same folder.   |

Any place that serves files will do, your institution's web space too: copy the folder there. The page needs no program
on the server, and works in a subfolder.

## Which form

- **A folder or a zip** (`-o my-app`, `-o my-app.zip`): what to take if you do not know. It opens by a double click and
  from any server.
- **One HTML file** (`-o my-app.html`): where only a single file can go. About 3 MB with a small structure: Mol\* is its
  light file there, without the sequence viewer, particles and WebGPU, unless your code names one of them (`--full`
  packs all of it). Many mail systems refuse an `.html`; zip it.
- **Modules** (`-o my-app --layout modules`): for a page many people visit. The picture is there sooner, but it opens
  from a server only, not by a double click.

**What the page reads as it runs** is packed where its code names it. An address that a script puts together is not
found by reading the script: `check` names what is missing, `--data` packs it, and `--record` runs the page once and
packs what it read.

## GitHub Pages, step by step

In the browser alone:

1. Unzip the package. On [github.com/new](https://github.com/new), make a repository, for example `my-app`. With a free
   account it has to be public.
2. Choose "uploading an existing file" and drop in what is _inside_ the folder, so that `index.html` is at the top.
   Commit.
3. Under Settings, Pages, set the source to "Deploy from a branch", then `main` and `/ (root)`. Save.
4. After a minute or two the page is at `https://your-name.github.io/my-app/`.

With `git`, from the packed folder, once the empty repository is there:

```sh
git init -b main
git add .
git commit -m "The page"
git remote add origin https://github.com/your-name/my-app.git
git push -u origin main
```

Then step 3. For a new version, pack again into the same folder, commit and push: `pack` leaves `.git` and a `CNAME`
alone.

A file added in the browser may have 25 MB, one pushed with `git` 100 MB; a site 1 GB, and about 100 GB of visits a
month. It is not for a shop. `pack` names a file that is over 25 MB. These are GitHub's numbers of December 2026:
[its page](https://docs.github.com/en/pages/getting-started-with-github-pages/github-pages-limits) has today's.

## Before you give out the address

- Open it on another computer and on a phone.
- Let somebody use it who has not seen it, and watch. What they stumble over is the next version.
- Name every source on the page itself, with its license.
- **Everybody can read all of it**: the structures, the numbers, and the app's source in `source/`. `--no-source` leaves
  the source out; the data has to be there for the page to show it.
- Keep your own folder. The next version is packed from it, not mended in the package.

**If you are an agent**: publishing is for the person to decide. Make the package, check it, say what in it others will
be able to read, and ask before you upload it anywhere.

## More

The guides under "Build with Mol\*" in the [UI Storybook](https://molstar.org/ui-storybook/) each go through one with a
live app:

| Guide                                           | What it is about                                                             |
| ----------------------------------------------- | ---------------------------------------------------------------------------- |
| An app of your own around a molecule            | a page with a table and a picture that answer each other                     |
| From the viewer to an app                       | a scene made in Struct\*, saved as a web page and changed from there         |
| A lesson about vitamin A, one request at a time | a page made with an agent, and what was asked for after its first version    |
| A presentation with live molecules              | a talk in HTML, with Mol\* on some of its slides beside charts and drawings  |
| Your own data beside a structure                | a genome ring, a structure and a table in one page, and how the data gets in |
| Send it, or put it on the web                   | which form for whom, and where it goes                                       |
| A page that opens fast                          | a still first, and three ways to put Mol\* in a page                         |

"Templates" there has the two pages that `new` writes. Every option is in the
[command's README](https://github.com/molstar/molstar/tree/master/cli/app#readme).
