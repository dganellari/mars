"""Check the shared-memory boundary and the launch record consumed by GalerkinPtx."""
import os
from pathlib import Path
import re
import struct
import subprocess
import sys
import tempfile

from marsir_paths import MIROPT, WORK

# Exactly 48 KiB stays static. Two larger packed buffers share a single dynamic
# allocation, with eight bytes of padding before the second buffer.
ir = """
module {
  func.func @limit(%a: memref<6144xf64> {mir.workgroup})
      attributes {mir.kernel, mir.allow_dynamic_shared} { return }
  func.func @big(%a: memref<6145xf64> {mir.workgroup}, %b: memref<1xf64> {mir.workgroup})
      attributes {mir.kernel, mir.allow_dynamic_shared} { return }
}
"""


def wrap(*options):
    return subprocess.run([MIROPT, '-', *options, '--mir-gpu-wrap'], input=ir, text=True,
                          check=True, stdout=subprocess.PIPE).stdout


def generate(out, p, *flags):
    path = Path(__file__).with_name('bp_gpu_pipeline.py')
    subprocess.run([sys.executable, '-B', str(path), 'bp3', str(p), *flags], check=True,
                   env=dict(os.environ, MARSIR_GENERATED=out))
    suffix = '_f32' if '--f32' in flags else ''
    return (Path(out) / f'bp3_p{p}{suffix}_sm90.ptx').read_text()


def launch(ptx):
    record = re.search(r'__launch\[(\d+)\] = \{([^}]+)\}', ptx)
    assert record
    size = int(record[1])
    assert size in (16, 24)
    data = bytes(map(int, record[2].split(','))).ljust(size, bytes(1))
    return struct.unpack('<' + 'q' * (size // 8), data)


nv = wrap()
assert '@limit() workgroup(' in nv and '@limit__launch' not in nv
assert 'dense<[32, 1, 49176]>' in nv and 'constant 49168 : index' in nv
assert '__scratch' not in wrap('--mir-set-target=target=amd')

Path(WORK).mkdir(parents=True, exist_ok=True)
with tempfile.TemporaryDirectory(dir=WORK) as out:
    # p=7 uses the old two-word record. Half-size FP32 scratch still fits at p=10.
    for p, flags in [(7, ()), (10, ('--f32',))]:
        ptx = generate(out, p, *flags)
        assert '.extern .shared' not in ptx and launch(ptx) == (64, 1)
    # A single warp normally has no launch record. Exercise the automatic
    # reduction to one element as well as the two-warp schedule.
    for lanes, flags in [(32, ('--lanes=32',)), (64, ())]:
        ptx = generate(out, 10, *flags)
        assert launch(ptx) == (lanes, 1, 57696)
        assert '.extern .shared .align 16 .b8 bp3_apply_p10__scratch[];' in ptx
        assert not re.search(r'\.shared .*\[\d+\]', ptx)
print('DYNAMIC SHARED GATE: PASS')
