"""Allow ``python -m pifbif`` as the conda-only entry point."""

from pifbif.cli import main

if __name__ == "__main__":
    main()
