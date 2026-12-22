import os
import shutil

import pytest

TEXT_FILES = os.path.join(os.path.dirname(__file__), "text_files")


@pytest.fixture
def sandbox(tmp_path, monkeypatch):
    """A fresh CWD with the named text fixture copied in.

    ``convert()``/``to_markdown()`` default to the CWD, so all generated
    directories land in ``tmp_path`` instead of the source tree.
    """
    monkeypatch.chdir(tmp_path)

    def _copy(name: str) -> str:
        dst = os.path.join(tmp_path, name)
        shutil.copy(os.path.join(TEXT_FILES, name), dst)
        return dst

    return _copy
