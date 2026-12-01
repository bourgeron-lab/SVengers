"""A worker killed by the memory limit ends the run with exit status 137,
which the Nextflow retry rule treats as a resource failure."""

from concurrent.futures.process import BrokenProcessPool

import pytest

from svengers import cli


def test_broken_pool_exits_137(monkeypatch):
    def boom():
        raise BrokenProcessPool("A process in the process pool was terminated abruptly")

    monkeypatch.setattr(cli, "app", boom)
    with pytest.raises(SystemExit) as e:
        cli.run()
    assert e.value.code == cli.EXIT_WORKER_KILLED == 137


def test_other_errors_propagate(monkeypatch):
    def boom():
        raise ValueError("bad input")

    monkeypatch.setattr(cli, "app", boom)
    with pytest.raises(ValueError):
        cli.run()
