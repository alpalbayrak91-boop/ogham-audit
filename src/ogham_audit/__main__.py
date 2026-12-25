"""Enable `python3 -m ogham_audit` execution."""

from .cli import main

if __name__ == "__main__":
    raise SystemExit(main())
