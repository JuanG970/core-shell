#!/usr/bin/env python
"""Run the electronic sweep and the growth-kinetics maps into results/.

    uv run python main.py

The video is a separate command: python -m core_shell_sim.cli animate
"""

from core_shell_sim.cli import main

if __name__ == "__main__":
    main(["sweep"])
    main(["kinetics"])
