import os
from pathlib import Path
import subprocess
import sys

import pytest
from sdp_ipm.sdpa import _run_process


@pytest.mark.skipif(os.name != "posix", reason="POSIX solver-wrapper process groups")
def test_timeout_stops_the_wrapper_and_its_solver_child(tmp_path):
    pidfile = tmp_path / "child-pid.txt"
    script = ("import subprocess, sys, time; from pathlib import Path; "
              "child=subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(30)']); "
              "Path(sys.argv[1]).write_text(str(child.pid)); print('started', flush=True); time.sleep(30)")
    with pytest.raises(subprocess.TimeoutExpired) as caught:
        _run_process([sys.executable, "-c", script, str(pidfile)], timeout=1)
    assert "started" in caught.value.stdout
    pid = int(pidfile.read_text())
    stat = Path(f"/proc/{pid}/stat")
    # A killed process may briefly remain a zombie awaiting init's reaping.
    if stat.exists():
        assert stat.read_text().split(") ", 1)[1].split()[0] == "Z"
