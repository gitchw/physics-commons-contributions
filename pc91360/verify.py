"""Replay the finite certificate and independent controls. Run python -B verify.py."""
from cover import cover
from local_bound import check_local
from tests import tests


if __name__ == "__main__":
    tests()
    print("Local maximum coefficient", check_local(), "< 1/36", flush=True)
    cover()
    print("PASS: I >= (13 + D)/108 for three sites on the cubic three-torus")
