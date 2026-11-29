#!/usr/bin/env python3
"""Tests for bin/utils.py.

Run directly (python3 tests/test_utils.py) or via pytest.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "bin"))

from utils import surviving_groups  # noqa: E402


def test_surviving_groups_keeps_family_with_any_instance():
    members = {"PF1": {"a", "b"}, "PF2": {"c"}, "PF3": {"d"}}
    assert surviving_groups({"a", "d"}, members) == {"PF1", "PF3"}


def test_surviving_groups_is_identity_in_ppi_mode():
    assert surviving_groups({"P1", "P2"}, None) == {"P1", "P2"}


if __name__ == "__main__":
    test_surviving_groups_keeps_family_with_any_instance()
    test_surviving_groups_is_identity_in_ppi_mode()
    print("ok")
