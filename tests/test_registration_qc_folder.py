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
