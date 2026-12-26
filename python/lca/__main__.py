"""The command ``lca``: runs the drivers of the installation, ``lca obmd 4 2 He4 all iso hardcore .`` (also ``python -m lca ...``).

The Moshinsky brackets of the installation are used and the tables of ``pairs`` and ``normob_iso`` go to the current directory; the environment variables
``LCA_MOSH_DIR`` and ``LCA_RESULTS_DIR`` change that."""
import os
import sys

from .run import find_root


def drivers(root):
    """The names of the drivers in ``root``."""
    folder = os.path.join(root, "bin")
    return sorted(f for f in os.listdir(folder) if not f.startswith(".") and os.access(os.path.join(folder, f), os.X_OK))


def main():
    try:
        root = find_root()
    except FileNotFoundError as e:
        sys.exit("[Error] %s" % e)
    known, args = drivers(root), sys.argv[1:]
    if not args or args[0] in ("-h", "--help"):
        print("usage: lca <driver> [arguments]; without arguments a driver prints its own usage\ndrivers: %s\ndata: %s" % (" ".join(known), os.path.join(root, "data")))
        return 0
    if args[0] not in known:
        print("[Error] unknown driver %r; known: %s" % (args[0], " ".join(known)), file=sys.stderr)
        return 2
    os.environ.setdefault("LCA_MOSH_DIR", os.path.join(root, "data", "mosh"))
    os.environ.setdefault("LCA_RESULTS_DIR", ".")
    sys.stdout.flush()
    os.execv(os.path.join(root, "bin", args[0]), args)


if __name__ == "__main__":
    sys.exit(main())
