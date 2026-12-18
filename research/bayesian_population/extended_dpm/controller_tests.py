"""Operational monitor regressions; no posterior draws or observations."""
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from .controller import scratch_size


class MonitorTests(unittest.TestCase):
    def test_atomic_directory_rename_during_walk(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);working=root/'chunk-000250.working';working.mkdir()
            (working/'parameters.npz').write_bytes(b'preserved checkpoint')
            (root/'stable.json').write_bytes(b'12345');walk=os.walk
            def moving_walk(*args,**kwargs):
                for entry in walk(*args,**kwargs):
                    if Path(entry[0])==root:working.rename(root/'chunk-000250')
                    yield entry
            with patch('os.walk',moving_walk):self.assertGreaterEqual(scratch_size(root),5)
            self.assertEqual(scratch_size(root),5+len(b'preserved checkpoint'))

    def test_file_rename_between_listing_and_stat(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);part=root/'state.json.part';part.write_bytes(b'checkpoint')
            (root/'stable.json').write_bytes(b'12345');walk=os.walk
            def moving_walk(*args,**kwargs):
                for entry in walk(*args,**kwargs):
                    if Path(entry[0])==root:part.rename(root/'state.json')
                    yield entry
            with patch('os.walk',moving_walk):self.assertGreaterEqual(scratch_size(root),5)
            self.assertEqual(scratch_size(root),15)

    def test_nontransient_filesystem_error_is_not_hidden(self):
        def inaccessible(root,onerror):
            onerror(PermissionError('injected unreadable directory'))
            return iter(())
        with patch('os.walk',inaccessible):
            with self.assertRaises(PermissionError):scratch_size(Path('/not-used'))


if __name__=='__main__':unittest.main(verbosity=2)
