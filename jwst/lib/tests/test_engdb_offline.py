"""Tests for engdb_tools that do not require DB connection."""

import os

import pytest
import requests

from jwst.lib.engdb_tools import ENGDB_Service

BAD_SERVER = "http://localhost"


def test_environmental_bad(jail_environ):
    # One for DAAPI, one for MAST
    os.environ["ENGDB_DAAPI_QUERY"] = BAD_SERVER
    os.environ["ENG_BASE_URL"] = BAD_SERVER
    with pytest.raises(requests.exceptions.ConnectionError, match="localhost"):
        service = ENGDB_Service()
        # Without an aliveness check for direct EngDB access, make a small test query instead
        service.get_values(
            mnemonic="SA_ZATTEST1",
            starttime="2022-02-02 22:24:57.797000",
            endtime="2022-02-02 22:25:57.797000",
        )


def test_bad_server():
    with pytest.raises(requests.exceptions.ConnectionError, match="localhost"):
        service = ENGDB_Service(BAD_SERVER)
        # Without an aliveness check for direct EngDB access, make a small test query instead
        service.get_values(
            mnemonic="SA_ZATTEST1",
            starttime="2022-02-02 22:24:57.797000",
            endtime="2022-02-02 22:25:57.797000",
        )
