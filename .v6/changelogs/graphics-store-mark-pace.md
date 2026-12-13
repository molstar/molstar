## Graphics

- A hover or selection on a particle page store no longer scans every slot: the marked count is kept (2.1M slots:
  1.0 ms → 0.013 ms a mark).
- A particle page store's first update or reset yields between the pages and members it writes (2M particles, 50
  targets: the longest span 84 ms → 6.8 ms).
