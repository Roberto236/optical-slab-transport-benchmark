import unittest

from slab_transport.cli import quick_checks


class SlabChecks(unittest.TestCase):
    def test_limiting_cases(self):
        quick_checks()
