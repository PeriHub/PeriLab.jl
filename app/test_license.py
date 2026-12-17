# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause
"""A license in the request headers reaches PeriLab instead of the server's own, and is not stored or returned.

    pip install fastapi httpx python-multipart && python -m app.test_license   (from the repo root)
"""

import os
import stat
import tempfile
import time
from pathlib import Path

tmp = Path(tempfile.mkdtemp())
fake = tmp / "PeriLab"
# prints its license; as a version check also which modules it unlocks
fake.write_text("""#!/bin/sh
echo "license=$LICENSE_KEY/$CONTENT_SIGNING_SECRET"
echo "PeriLab 9.9.9 licensed_modules=$LICENSE_KEY"
""")
fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
os.environ.update(PERILAB_BIN=str(fake), PERILAB_JOBS_DIR=str(tmp / "jobs"),
                  LICENSE_KEY="server", CONTENT_SIGNING_SECRET="s0")

from fastapi.testclient import TestClient  # noqa: E402

from app import main  # noqa: E402

SENT = {"X-License-Key": "sent", "X-Content-Signing-Secret": "s1"}


def test_license():
    client = TestClient(main.app)
    deck = {"input_file": ("a.yaml", b"PeriLab:\n")}
    for headers, expected in (({}, "license=server/s0"), (SENT, "license=sent/s1")):
        job = client.post("/jobs", files=deck, headers=headers).json()
        while client.get(f"/jobs/{job['id']}").json()["status"] in ("queued", "running"):
            time.sleep(0.05)
        folder = tmp / "jobs" / job["id"]
        assert expected in (folder / "console.txt").read_text()
        assert "s1" not in (folder / "job.json").read_text() + str(client.get("/jobs").json())
    assert client.post("/jobs", files=deck, headers={"X-License-Key": "sent"}).status_code == 400
    for headers, module in (({}, "server"), (SENT, "sent"), ({}, "server")):  # one doesn't replace the other
        for _ in range(100):
            if client.get("/health", headers=headers).json()["license_error"] is None:
                break
            time.sleep(0.05)
        assert client.get("/health", headers=headers).json()["licensed_modules"] == [module]


if __name__ == "__main__":
    test_license()
    print("ok")
