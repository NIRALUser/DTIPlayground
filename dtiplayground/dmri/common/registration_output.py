#
#   common/registration_output.py
#
#   Choosing one registration output when a scan holds several (e.g. two runs of the dmriprep DTI_Register module in
#   two folders of a session): the folder name given with --registration-folder by
#     dmrifiberprofile qc-registration
#     dmrifiberprofile run -i <folder> / make-datasheet
#
import fnmatch
import os


def in_registration_folder(path, root, folder):
    """True when a folder of *path* below *root* is named *folder* (a name or an fnmatch pattern, e.g. ``DTI_Reg*``);
    always True without a *folder*. The folders of *root* itself don't count."""
    if not folder:
        return True
    rel = os.path.relpath(os.path.dirname(os.path.abspath(path)), os.path.abspath(root))
    return any(fnmatch.fnmatchcase(part, folder) for part in rel.split(os.sep) if part not in ("", ".", ".."))
