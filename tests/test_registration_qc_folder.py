"""dmrifiberprofile qc-registration --registration-folder: choosing one of several registrations of a session."""
import os
import tempfile
import unittest

from dtiplayground.dmri.fiberprofile.analysis import registration_qc as rq


def _touch(path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    open(path, 'w').close()


class RegistrationFolder(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = self.tmp.name
        ses = os.path.join(self.root, 'sub-001', 'ses-012m')
        for run in ('DTI_Register', 'DTI_Register_run2'):
            for m in ('FA', 'MD', 'RD', 'AD'):
                _touch(os.path.join(ses, run, f'sub-001_ses-012m_dwi_Registered_{m}.nii.gz'))
        for m in ('FA', 'MD'):
            _touch(os.path.join(ses, 'AtlasReg', f'sub-001_ses-012m_dwi_Deformed{m}.nii.gz'))
            _touch(os.path.join(ses, 'AtlasReg2', f'sub-001_ses-012m_dwi_Deformed{m}.nii.gz'))

    def tearDown(self):
        self.tmp.cleanup()

    def _folders(self, sessions):
        return {os.path.basename(os.path.dirname(p)) for s in sessions for p in s['scalars'].values()}

    def test_default_takes_the_first_path(self):
        s = rq.find_sessions(self.root)
        self.assertEqual(len(s), 1)
        self.assertEqual(os.path.basename(os.path.dirname(s[0]['scalars']['FA'])), 'AtlasReg')
        self.assertEqual(os.path.basename(os.path.dirname(s[0]['scalars']['RD'])), 'DTI_Register')

    def test_named_folder(self):
        s = rq.find_sessions(self.root, registration_folder='DTI_Register_run2')
        self.assertEqual(len(s), 1)
        self.assertEqual(self._folders(s), {'DTI_Register_run2'})
        self.assertEqual(sorted(s[0]['scalars']), ['AD', 'FA', 'MD', 'RD'])

    def test_pattern(self):
        s = rq.find_sessions(self.root, registration_folder='*_run2')
        self.assertEqual(self._folders(s), {'DTI_Register_run2'})

    def test_first_layout_folder(self):
        s = rq.find_sessions(self.root, registration_folder='AtlasReg2')
        self.assertEqual(self._folders(s), {'AtlasReg2'})
        self.assertEqual(sorted(s[0]['scalars']), ['FA', 'MD'])

    def test_no_match(self):
        self.assertEqual(rq.find_sessions(self.root, registration_folder='Missing'), [])

    def test_root_name_does_not_match(self):
        ## a folder of the --data-dir path itself is not a registration folder
        name = os.path.basename(self.root)
        self.assertFalse(rq.in_registration_folder(
            os.path.join(self.root, 'sub-001', 'x_Registered_FA.nii.gz'), self.root, name))


if __name__ == '__main__':
    unittest.main()


class AgeFromPath(unittest.TestCase):
    """The age regex is tried on the session name, then on the file name and the folders of the scan, nearest first."""
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = self.tmp.name

    def tearDown(self):
        self.tmp.cleanup()

    def _ages(self, rel, **kw):
        _touch(os.path.join(self.root, rel))
        return {s['id']: s['age'] for s in rq.find_sessions(self.root, **kw)}

    def test_session_folder_when_the_file_session_has_no_age(self):
        self.assertEqual(self._ages('sub-01/ses-12m/dwi/sub-01_ses-V02_dwi_Registered_FA.nii.gz'),
                         {'sub-01_ses-V02_dwi': 12.0})

    def test_session_folder_when_the_file_has_no_session(self):
        self.assertEqual(self._ages('sub-01/ses-12m/dwi/scan_dwi_Registered_FA.nii.gz'), {'sub-01_ses-12m_scan_dwi': 12.0})

    def test_session_name_wins_over_the_folders(self):
        self.assertEqual(self._ages('sub-01/ses-24m/sub-01_ses-06m_dwi_Registered_FA.nii.gz'),
                         {'sub-01_ses-06m_dwi': 6.0})

    def test_nearest_folder_first_with_a_custom_regex(self):
        import re
        ages = self._ages('cohort_36mo/sub-01/visit_12mo/ses-1/sub-01_ses-1_dwi_Registered_FA.nii.gz',
                          age_re=re.compile(r'(\d+)mo'))
        self.assertEqual(ages, {'sub-01_ses-1_dwi': 12.0})

    def test_no_age_anywhere(self):
        self.assertEqual(self._ages('sub-01/ses-V02/sub-01_ses-V02_dwi_Registered_FA.nii.gz'),
                         {'sub-01_ses-V02_dwi': None})
        self.assertEqual(self._ages('sub-01/ses-V02/sub-01_ses-V02_dwi_Registered_FA.nii.gz', age_fallback=30.0),
                         {'sub-01_ses-V02_dwi': 30.0})

    def test_table_wins_over_the_path(self):
        self.assertEqual(self._ages('sub-01/ses-12m/sub-01_ses-V02_dwi_Registered_FA.nii.gz',
                                    age_table={('01', 'v02'): 14.0}),
                         {'sub-01_ses-V02_dwi': 14.0})
