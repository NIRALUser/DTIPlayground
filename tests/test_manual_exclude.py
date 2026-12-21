import unittest

from dtiplayground.dmri.preprocessing.modules.MANUAL_Exclude.MANUAL_Exclude import MANUAL_Exclude


class ParseGradientListTest(unittest.TestCase):
    """gradientsToExclude of MANUAL_Exclude: a list, or a comma separated string as the web UI's Volume Selector
    sends it; an empty selection excludes nothing instead of failing the run."""

    def test_empty(self):
        for value in ('', '  ', ',', None, []):
            self.assertEqual(MANUAL_Exclude.parseGradientList(value), [], repr(value))

    def test_string(self):
        self.assertEqual(MANUAL_Exclude.parseGradientList('3,5'), [3, 5])
        self.assertEqual(MANUAL_Exclude.parseGradientList(' 3, 5 ,'), [3, 5])

    def test_list(self):
        self.assertEqual(MANUAL_Exclude.parseGradientList([3, '5']), [3, 5])

    def test_invalid(self):
        with self.assertRaises(ValueError):
            MANUAL_Exclude.parseGradientList('3,a')


if __name__ == '__main__':
    unittest.main()
