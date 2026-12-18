"""Allow running as ``python -m molsolvkit``."""

from .cli import main

if __name__ == "__main__":
    raise SystemExit(main())
