import json
import sympy as sp

from sdp_ipm.instances import suite
from sdp_ipm.serialization import check_certificate_file, write_certificate


def test_portable_certificate_and_tampering(tmp_path):
    path = tmp_path / "certificate.json"
    p = suite()[0].problem
    write_certificate(path, p, sp.diag(1, 0), [sp.S.Zero], "1e-50")
    assert check_certificate_file(path).valid
    data = json.loads(path.read_text())
    data["X"][0][0] = "2"
    path.write_text(json.dumps(data))
    assert not check_certificate_file(path).valid
