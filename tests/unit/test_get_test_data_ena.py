"""tools/get_test_data.sh retries what ENA refuses or cuts short, and reports a run as missing only on a 404."""
import gzip
import http.server
import pathlib
import random
import re
import subprocess
import threading

import pytest

SCRIPT = pathlib.Path(__file__).resolve().parents[2] / "tools" / "get_test_data.sh"
LINES = [f"{random.Random(i).getrandbits(400):x}" for i in range(4000)]
FASTQ = gzip.compress("".join(f"{line}\n" for line in LINES).encode())


@pytest.fixture
def ena():
    seen = {}

    class Handler(http.server.BaseHTTPRequestHandler):
        def do_HEAD(self):
            seen[self.path] = seen.get(self.path, 0) + 1
            if "ERR000001" in self.path:  # refused twice, then served
                code = {1: 403, 2: 503}.get(seen[self.path], 200)
            elif "ERR000002" in self.path:  # refused every time
                code = 403
            else:
                code = 404
            self.send_response(code)
            self.end_headers()

        def do_GET(self):
            seen[self.path] = seen.get(self.path, 0) + 1
            cut = "always" in self.path or ("once" in self.path and seen[self.path] == 1)
            body = FASTQ[: len(FASTQ) // 3] if cut else FASTQ
            self.send_response(200)
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            try:
                self.wfile.write(body)
            except (BrokenPipeError, ConnectionResetError):
                pass

        def log_message(self, format, *args):
            pass

    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    yield f"http://127.0.0.1:{server.server_port}"
    server.shutdown()


def run(base, command):
    text = SCRIPT.read_text()
    parts = [re.search(r"^WGET=.*\n", text, re.M)]
    parts += [
        re.search(rf"^{name}\(\) \{{\n.*?^\}}\n", text, re.M | re.S)
        for name in ("ena_has_file", "ena_dir_for", "fetch_head")
    ]
    assert all(parts), "a function under test is not in the script"
    functions = [part.group(0) for part in parts if part]
    return subprocess.run(
        ["bash", "-c", "\n".join(["set -euo pipefail", f"ENA_FASTQ={base}", "ENA_WAIT=0", *functions, command])],
        capture_output=True, text=True,
    )


def test_refused_requests_are_retried(ena):
    result = run(ena, "ena_dir_for ERR000001")
    assert (result.returncode, result.stdout) == (0, f"{ena}/ERR000/ERR000001/\n")


def test_lasting_refusal_is_not_reported_as_a_missing_run(ena):
    result = run(ena, "ena_dir_for ERR000002")
    assert result.returncode == 2
    assert "403" in result.stderr


def test_absent_run_is_reported_as_missing(ena):
    assert run(ena, "ena_dir_for ERR000003").returncode == 1


@pytest.mark.parametrize("wanted, expected", [(3000, 3000), (9999, 4000)])
@pytest.mark.parametrize("name", ["whole", "once"])
def test_cut_transfer_is_started_again(ena, tmp_path, name, wanted, expected):
    out = tmp_path / "reads.gz"
    result = run(ena, f"fetch_head {ena}/{name} {wanted} {out}")
    assert result.returncode == 0, result.stderr
    assert gzip.decompress(out.read_bytes()).decode().splitlines() == LINES[:expected]


def test_transfer_cut_every_time_stops_the_script(ena, tmp_path):
    result = run(ena, f"fetch_head {ena}/always 3000 {tmp_path / 'reads.gz'}; echo went on")
    assert result.returncode == 1
    assert "went on" not in result.stdout
    assert "of 3000 lines" in result.stderr
