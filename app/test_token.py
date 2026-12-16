# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause
"""PERILAB_API_TOKEN closes every endpoint; without it the API stays open.

    pip install fastapi httpx python-multipart && python -m app.test_token   (from the repo root)
"""

import os
import tempfile

os.environ["PERILAB_JOBS_DIR"] = tempfile.mkdtemp()

from fastapi.testclient import TestClient  # noqa: E402

from app import main  # noqa: E402


def test_token():
    client = TestClient(main.app)
    deck = {"input_file": ("a.yaml", b"PeriLab:\n")}
    main.API_TOKEN = ""
    assert client.get("/jobs").status_code == 200
    main.API_TOKEN = "secret"
    for headers in ({}, {"X-PeriLab-Token": "wrong"}, {"X-PeriLab-Token": "ä".encode()}):
        assert client.get("/health", headers=headers).status_code == 401
        assert client.post("/jobs", files=deck, headers=headers).status_code == 401
        assert client.get("/jobs/x/files/y", headers=headers).status_code == 401
    assert main.manager.jobs == {}
    assert client.get("/jobs", headers={"X-PeriLab-Token": "secret"}).status_code == 200


if __name__ == "__main__":
    test_token()
    print("ok")
