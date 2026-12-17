# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause
"""/health with a failing license check: fast, one probe, version reported, error set.

    pip install fastapi python-multipart && python -m app.test_health   (from the repo root)
"""

import os
import stat
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

tmp = Path(tempfile.mkdtemp())
calls = tmp / "calls"
fake = tmp / "PeriLab"
# a PeriLab whose license server answers 404 after a slow start
fake.write_text(f"""#!/bin/sh
echo x >> {calls}
sleep 2
echo "PeriLab 9.9.9 commit=abc licensed_modules="
echo "license_error: POST https://lic/api/v1/validate failed with HTTP status 404" >&2
exit 1
""")
fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
os.environ.update(PERILAB_BIN=str(fake), PERILAB_JOBS_DIR=str(tmp / "jobs"),
                  PERILAB_VERSION_FILE=str(Path(__file__).parents[1] / "Project.toml"),
                  PERILAB_COMMIT="abc")

from app import main  # noqa: E402


def test_health_license_failure():
    start = time.monotonic()
    with ThreadPoolExecutor(20) as pool:
        results = list(pool.map(lambda _: main.health({}), range(40)))
    assert time.monotonic() - start < 1, "health blocked on the license probe"
    assert results[0]["perilab_version"] == main._parse_perilab_version() is not None
    assert results[0]["perilab_commit"] == "abc"

    time.sleep(3)  # the probe finishes
    h = main.health({})
    assert h["licensed_modules"] == []
    assert h["license_error"] == "POST https://lic/api/v1/validate failed with HTTP status 404"
    for _ in range(20):  # failure is cached: no new probe within LICENSE_RETRY_S
        main.health({})
    time.sleep(0.5)
    assert len(calls.read_text().splitlines()) == 1


if __name__ == "__main__":
    test_health_license_failure()
    print("ok")
