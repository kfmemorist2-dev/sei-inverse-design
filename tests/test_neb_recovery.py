"""Regression for the actual one-byte PAW separator failure."""
from pathlib import Path
import io
import sys
import tarfile
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from resume_diffusion_pilot import prepare_raw_paw


class PawRecoveryTests(unittest.TestCase):
    def test_raw_dataset_separator_is_preserved_and_mismatch_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            # Synthetic, unlicensed fixture; S begins directly after Li's newline.
            blocks=[b'fixture Li\nEnd of Dataset\n',b'fixture S\nEnd of Dataset\n']
            archive=root/'fake.tar.gz'
            with tarfile.open(archive,'w:gz') as stream:
                for species,data in zip(['Li_sv','S'],blocks):
                    info=tarfile.TarInfo(species+'/POTCAR');info.size=len(data)
                    stream.addfile(info,io.BytesIO(data))
            reference=root/'reference';reference.write_bytes(b''.join(blocks))
            prepare_raw_paw(archive,root/'tree',reference)
            self.assertEqual((root/'tree/S/POTCAR').read_bytes(),blocks[1])
            reference.write_bytes(blocks[0]+b'\n'+blocks[1])
            with self.assertRaisesRegex(ValueError,'differ'):
                prepare_raw_paw(archive,root/'tree',reference)


if __name__=='__main__':unittest.main()
