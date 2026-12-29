## Graphics

- Fix clicks and hovers that never found anything on a slow GPU: a pick not read back within about 100 ms was given up
  and drawn again, each time behind the one before. It is now given up later each time
