"""Run the comparator with controlled executable outputs, including false greens."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from compare_first_sweep import normalize

PRODUCER = r'''
from hashlib import sha256
from pathlib import Path
import struct
name=Path(__file__).name
name={'wfn-estimator': 'rwfnestimate', 'spin-angular': 'rangular', 'mcdhf': 'rmcdhf'}.get(name, name)
mode=Path(__file__).parent.name
def record(data): return struct.pack('<i',len(data))+data+struct.pack('<i',len(data))
def wave():
    return struct.pack('<8s6i5d', b'RAD--WFN', 1, 1, 1, -1, 1, 0, -1., 0., 0., 1., 0.)
if name=='rwfnestimate':
    Path('sweep.initial.wfn').write_bytes(wave())
elif name=='rangular':
    name_out='sweep.mcp' if mode=='named_mcp' else 'sweep.spin-angular'
    digest=sha256(Path('sweep_desc.parquet').read_bytes()).hexdigest().encode()
    if mode=='mcp_digest': digest=b'0'*64
    header=struct.pack('<8s64s8i6q2qd2i',b'ANG-CSFS',digest,184,88,64,120,0,1,215,1,42,1,1,1,2,0,184,336,1e-10,0,1)
    block=struct.pack('<2i10q',0,1,1,0,1,1,0,0,272,280,304,336)
    data=header+block+struct.pack('<8i4q',0,1,1,0,0,0,1,0,0,0,0,0)+struct.pack('<2q8s',360,42,b'ANG-DONE')
    if mode!='missing': Path(name_out).write_bytes(data[:-1] if mode=='missing_record' else data)
    Path('sweep.spin-angular.log').write_text('angle 1.0\n')
else:
    Path('sweep.wfn').write_bytes(wave())
    digest=sha256(Path('sweep_desc.parquet').read_bytes()).hexdigest().encode()
    if mode=='digest': digest=b'0'*64
    signature=b'BAD--MIX' if mode=='signature' else b'CSF--MIX'
    Path('sweep.mix').write_bytes(struct.pack('<8s5q64s',signature,2,1,1,1,1,digest)+
        struct.pack('<6qqdd',0,1,1,1,0,176,1,-1.,1.))
    Path('sweep.mcdhf.log').write_text('input fixed\n')
    Path('sweep.rmcdhf.summary').write_text('Energy '+('2.0' if mode=='energy' else '1.0')+'\n')
    print('Iteration number '+('2' if mode=='iteration' else '1'))
    print('Maximum iterations in SCF Exceeded.')
    if mode=='duplicate': print('Maximum iterations in SCF Exceeded.')
    if mode in ('detailed','wrong_reason'):
        print('Self-consistent field did not converge within maximum_scf_iterations = 1')
        print('SCF stop reason='+('joint' if mode=='wrong_reason' else 'limit')+' iteration=1 energy=first')
    if mode=='nan': print('diagnostic NaN')
    if mode=='warning': print('WARNING: changed diagnostic')
    if mode=='truncated': Path('sweep.mix').write_bytes(b'bad')
    if mode=='empty': Path('sweep.spin-angular').write_bytes(b'')
    if mode=='extra': Path('spin-angular.34').write_bytes(record(b'fixture'))
print('Wall time:')
print('123 seconds' if mode=='time' else '0 seconds')
print('  Time (Hr/Min/Sec): '+('23/59/59.999' if mode=='time' else '00/00/00.000'))
if mode!='unfinished': print(('wfn-estimator' if name=='rwfnestimate' else name.upper())+': Execution complete.')
'''

CONVERTER = r'''
from pathlib import Path
import sys
output=Path(sys.argv[3])
output.write_text('simulated descriptor')
output.with_name('sweep_header.toml').write_text('simulated header')
'''


class FirstSweepTests(unittest.TestCase):
    def compare(self, mode: str, *, both: bool = False, optimized: bool = False) -> subprocess.CompletedProcess[str]:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            converter = root / "rcsfs"
            converter.write_text("#!" + sys.executable + "\n" + CONVERTER)
            converter.chmod(0o700)
            dirs = [root / 'reference' / (mode if both else 'good'), root / 'candidate' / mode]
            for directory in dirs:
                names = ('wfn-estimator', 'spin-angular', 'mcdhf')
                if mode == 'retired_programs':
                    names = ('rwfnestimate', 'rangular', 'rmcdhf')
                directory.mkdir(parents=True)
                for name in names:
                    binary = directory / name
                    binary.write_text('#!'+sys.executable+'\n'+PRODUCER)
                    binary.chmod(0o700)
            result = subprocess.run([sys.executable, *(['-O'] if optimized else []),
                str(Path(__file__).with_name('compare_first_sweep.py')), '--reference-bindir', str(dirs[0]),
                '--candidate-bindir', str(dirs[1]), '--output', str(root/'result')],
                env=os.environ | {"RCSFS_TEST_CLI": str(converter)}, capture_output=True, text=True)
            self.assertTrue((root/'result/comparison.json').is_file())
            return result

    def test_only_documented_metadata_can_differ(self) -> None:
        for mode in ('good', 'time'):
            result = self.compare(mode)
            self.assertEqual(result.returncode, 0, result.stderr)
        result = self.compare("detailed", both=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertNotEqual(normalize('time step 1\n'), normalize('time step 2\n'))
        first = ("Date and Time: 2026-11-24 10:00:00.010 +0800\n"
                 "Finish Date and Time: 2026-11-24 10:00:03.030 +0800\n"
                 "Wall time: 3 seconds\n")
        second = ("Date and Time: 2026-11-24 11:00:00.010 +0800\n"
                  "Finish Date and Time: 2026-11-24 11:00:09.090 +0800\n"
                  "Wall time: 9 seconds\n")
        self.assertEqual(normalize(first), normalize(second))
        self.assertNotEqual(normalize(first), normalize(second + "Wall time: unavailable\n"))

    def test_changed_science_warning_iteration_or_completion_fails(self) -> None:
        for mode in ('warning', 'energy', 'iteration', 'unfinished'):
            with self.subTest(mode=mode):
                self.assertNotEqual(self.compare(mode).returncode, 0)

    def test_matching_invalid_or_incomplete_outputs_fail(self) -> None:
        for mode in ('duplicate', 'wrong_reason', 'named_mcp', 'retired_programs', 'nan', 'missing', 'empty', 'extra', 'truncated', 'unfinished', 'missing_record', 'digest', 'mcp_digest', 'signature'):
            with self.subTest(mode=mode):
                self.assertNotEqual(self.compare(mode, both=True, optimized=True).returncode, 0)


if __name__ == '__main__':
    unittest.main()
