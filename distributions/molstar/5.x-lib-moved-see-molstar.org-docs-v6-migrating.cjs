throw new Error(
  "[molstar] 'molstar/lib/…' was 5.x: in 6 its modules are packages of their own (@molstar/engine, @molstar/model …), and 'molstar' has mount and structure. " +
    'Which module went where: https://molstar.org/docs/v6/start/migrating-from-v5/ — or stay on 5.x: npm install molstar@^5',
);
