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

    def test_single_number(self):
        # The protocol loader turns "5" into 5.0 (pipeline._num)
        for value in (5, 5.0, '5', '5.0', [5.0]):
            self.assertEqual(MANUAL_Exclude.parseGradientList(value), [5], repr(value))

    def test_invalid(self):
        for value in ('3,a', 2.5, '3,2.5'):
            with self.assertRaises(ValueError, msg=repr(value)):
                MANUAL_Exclude.parseGradientList(value)

    def test_through_protocol_loader(self):
        """The values as a protocol file delivers them to the module, after pipeline._load_protocol."""
        from dtiplayground.dmri.common.pipeline import _num
        for raw, expected in (('5', [5]), ('3,5', [3, 5]), ('', []), ('0', [0]), ([3, 5], [3, 5])):
            self.assertEqual(MANUAL_Exclude.parseGradientList(_num(raw)), expected, repr(raw))


if __name__ == '__main__':
    unittest.main()
