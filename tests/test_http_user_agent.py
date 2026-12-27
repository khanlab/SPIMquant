"""Downloads from Zenodo identify themselves (see http_user_agent.py)."""

import asyncio
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "spimquant/workflow/scripts"))

plugin = pytest.importorskip("snakemake_storage_plugin_cached_http")
from http_user_agent import USER_AGENT, identify_downloads  # noqa: E402


class Provider:
    """What StorageProvider.client needs of a provider."""

    def __init__(self):
        self.settings = plugin.StorageProviderSettings()
        self._client = None
        self._client_refcount = 0


def _agent(headers=None):
    async def run():
        provider = Provider()
        async with plugin.StorageProvider.client(provider) as client:
            client.headers.update(headers or {})
            # nested use shares the client
            async with plugin.StorageProvider.client(provider) as nested:
                assert nested is client
                return client.headers["User-Agent"]

    return asyncio.run(run())


@pytest.fixture
def patched(monkeypatch):
    # restores the plugin afterwards
    monkeypatch.setattr(plugin.StorageProvider, "client", plugin.StorageProvider.client)
    identify_downloads()
    identify_downloads()  # the Snakefile can be read more than once


def test_default_user_agent_is_replaced(patched):
    assert _agent() == USER_AGENT


def test_other_user_agent_is_kept(patched):
    assert _agent({"User-Agent": "mine/1.0"}) == "mine/1.0"
