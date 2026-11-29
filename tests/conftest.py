"""Shared fixtures. The three fake atlases are built once per session, in memory."""

from __future__ import annotations

import socket

import pytest

from pipeline import evidence, fixtures
from pipeline.geneids import harmonise


@pytest.fixture(autouse=True)
def no_network(monkeypatch):
    """The pipeline must run offline: any attempt to open a socket fails the test."""

    def guard(*args, **kwargs):
        raise AssertionError("network access attempted at runtime")

    monkeypatch.setattr(socket, "socket", guard)
    monkeypatch.setattr(socket, "create_connection", guard)


@pytest.fixture(scope="session")
def raw():
    """The three fixtures exactly as their makers return them."""
    return {name: maker() for name, maker in fixtures.MAKERS.items()}


@pytest.fixture(scope="session")
def atlases(raw):
    """The three fixtures after harmonise(): Ensembl IDs as var_names."""
    return harmonise(raw)


@pytest.fixture(scope="session")
def scores_dir(tmp_path_factory):
    """A throwaway scores directory: tests never write into outputs/scores/."""
    return tmp_path_factory.mktemp("scores")


@pytest.fixture(scope="session")
def dge(scores_dir):
    """The authors' DGE table (default contrast), loaded once: reading the workbook takes seconds."""
    return evidence.load_dge(out_dir=scores_dir)
