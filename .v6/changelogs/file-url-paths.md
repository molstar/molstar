## Core: file URLs in Node.js

- Fix reading a `file://` URL in Node.js (`setFSModule`, also its range reads): its path is now decoded (a space written
  `%20` was read as is) and a Windows drive's leading slash dropped (`file:///C:/data/a.cif` was read as
  `/C:/data/a.cif`); a query or fragment is no longer read as part of the path.
