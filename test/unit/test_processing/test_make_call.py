"""Tests for GenericProc._make_call."""

import threading

import pytest

from censo.processing import XtbProc


@pytest.mark.parametrize(
    "script, expected",
    [
        # more stderr than a pipe buffer holds (MPI/UCX warnings can do this)
        ("head -c 200000 /dev/zero | tr '\\0' x >&2", "x" * 200000),
        # a background child keeps stderr open after the program itself exits (MPI ranks can do this)
        ("echo warning >&2; sleep 20 &", "warning\n"),
    ],
    ids=["full-stderr", "child-holds-stderr"],
)
def test_make_call_does_not_hang_on_stderr(tmp_path, script, expected, parallel_setup):
    proc = XtbProc(tmp_path)
    result: dict[str, tuple[int, str]] = {}
    thread = threading.Thread(
        target=lambda: result.update(
            out=proc._make_call(["sh", "-c", script], str(tmp_path / "out"), tmp_path)
        ),
        daemon=True,
    )
    thread.start()
    thread.join(timeout=10)
    assert not thread.is_alive(), "_make_call hangs while the program writes to stderr"
    returncode, errors = result["out"]
    assert returncode == 0
    assert errors == expected
