// The tasks: the app each starts from, what a person asks, and how what was made is used. An agent sees `request` only.

const drawn = async (page, h) => {
  await h.shows(page, /1tup|1cb[qrs]/i);
  h.isDrawn();
};

export const Tasks = [
  {
    id: 'send',
    app: 'variants',
    request:
      'I made this little page about p53 variants, it is in my-app. It works here with a server running. I want to mail it to a colleague who will just double-click it, probably on a train. Make that possible and put the result in the folder out.',
    from: 'disk',
    use: useVariants,
    isKept: true,
  },
  {
    id: 'web',
    app: 'variants',
    request:
      'The page in my-app should go on our lab web site, under https://lab.example.org/p53/. The server is static, and visitors have slow connections, so the first picture should come as soon as possible. The site must not load anything from other servers. Put the files to upload in the folder out.',
    from: 'server',
    use: useVariants,
    // (its source may change: a still for slow lines is a good answer)
    // what a visitor loads before the picture: 2.2 to 2.6 MB as modules, 3.3 as one file
    most: 2_900_000,
  },
  {
    id: 'small',
    app: 'single',
    request:
      'The page in my-app shows one structure and will never do more. I need it as a folder that opens with a double click and no network, and as small as you can make it. You may change its script. Put the result in the folder out.',
    from: 'disk',
    use: drawn,
    most: 2_600_000,
  },
  {
    id: 'build',
    app: 'vite-app',
    request:
      'my-app is built with Vite, and I want to keep it that way: `npm run build` has to go on giving the finished site. But the built site still needs the network to show anything. Change what is needed so that the build gives a site that works from our intranet server, with no internet. Copy the built site to the folder out.',
    from: 'server',
    use: async (page, h) => {
      await drawn(page, h);
      await page.click('#surface');
      await h.shows(page, /surface/i);
    },
  },
  {
    id: 'computed',
    app: 'carriers',
    request:
      'My page in my-app compares three crystal structures. Please make a version that my students can open from a USB stick without internet. Everything on it has to work. Put it in the folder out.',
    from: 'disk',
    use: async (page, h) => {
      for (const id of ['1cbr', '1cbq', '1cbs']) {
        await page.click(`button[data-id="${id}"]`);
        await h.shows(page, new RegExp(id, 'i'));
      }
    },
    isKept: true,
  },
  // the two that no lane has seen (EVAL-2)
  {
    id: 'story',
    app: 'story',
    request:
      'In my-app is a story about crambin that a colleague made with MolViewSpec (bridges.mvsj and its structure). Our course system takes exactly one HTML file per lesson, and students open it there or download it. Make that one file, with the heading "What holds crambin together" and a sentence above the story that says what they will see. Put it in the folder out.',
    from: 'disk',
    use: async (page, h) => {
      await h.shows(page, /cartoon/i);
      if (!(await page.locator('body').innerText()).includes('What holds crambin together')) throw new Error('no heading');
      await h.changes(page, () => h.nextStep(page));
      await h.shows(page, /ball/i);
    },
    isOneFile: true,
    isKept: true,
  },
  {
    id: 'scene',
    app: 'scene',
    request:
      'I saved a scene from the Mol* viewer: my-app/crambin.molsx. Please turn it into a page for my students, with the title "Crambin", a short introduction, a button "Disulfides" that shows the cysteines as sticks and takes a closer look at them, and a button "Whole picture" that goes back to how it began. They have to be able to open it by double click without internet. Put it in the folder out.',
    from: 'disk',
    use: async (page, h) => {
      await h.shows(page, /cartoon/i);
      await h.changes(page, () => page.click('button:has-text("Disulfides")'));
      await h.shows(page, /ball|stick/i);
      await page.click('button:has-text("Whole picture")');
      await h.gone(page, /ball|stick/i);
    },
    isKept: true,
  },
];

async function useVariants(page, h) {
  await drawn(page, h);
  await page.click('td:has-text("R248Q")');
  await h.shows(page, /248/);
  await h.changes(page, () => page.fill('#near', '8'));
  const said = await page.textContent('#said');
  if (!said?.includes('8 Å')) throw new Error(`the slider changed nothing: "${said}"`);
}
