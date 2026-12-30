"""Runtime guard: refuse Python optimization flags (-O, -OO, PYTHONOPTIMIZE)."""
import os
import sys


def enforce_no_optimize() -> None:
    if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", ""):
        sys.stderr.write(
            "ERROR: Optimization (-O/-OO/PYTHONOPTIMIZE) is forbidden; "
            "all assertions must remain active.\n"
        )
        raise SystemExit(2)


if __name__ == "__main__":
    enforce_no_optimize()
