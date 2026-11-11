import sys

from .cli import main

# Guarded: design workers are spawned processes that re-import this module.
if __name__ == "__main__":
    sys.exit(main())
