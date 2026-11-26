#!/usr/bin/env python3
# print the size in bytes of everything under a folder, like du -sb
# on Windows it is much faster than du (1.7 s against more than 40 min over env/)
# because os.scandir gets the sizes from the folder listing, while Git Bash's du opens every file

import os
import sys


def tree_bytes(top):
    total = 0
    seen = set()
    stack = [top]
    while stack:
        d = stack.pop()
        try:
            it = os.scandir(d)
        except OSError:  # locked, or gone between listing and opening
            continue
        with it:
            for e in it:
                try:
                    if e.is_dir(follow_symlinks=False):
                        stack.append(e.path)
                    elif e.is_file(follow_symlinks=False):
                        st = e.stat(follow_symlinks=False)
                        # count each hard link only once
                        # Windows listings give no inode, which is why 01_install.sh deletes the conda package cache
                        key = (st.st_dev, st.st_ino)
                        if st.st_ino and key in seen:
                            continue
                        if st.st_ino:
                            seen.add(key)
                        total += st.st_size
                except OSError:
                    continue
    return total


if __name__ == "__main__":
    for p in sys.argv[1:]:
        print(tree_bytes(p) if os.path.isdir(p) else (os.path.getsize(p) if os.path.exists(p) else 0))
