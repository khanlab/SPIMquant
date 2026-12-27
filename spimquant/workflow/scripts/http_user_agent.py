"""Make the downloads of the cached-http storage plugin work with Zenodo.

Zenodo answers HTTP 403 to the default User-Agent of httpx, which the plugin
sends. It asks API clients to identify themselves. The plugin will do that itself
(PyPSA/snakemake-storage-plugin-cached-http#12); this module can go once we
require a release with it. Until then, ``identify_downloads`` replaces the header,
and only when it is still the httpx default.
"""

from contextlib import asynccontextmanager

USER_AGENT = (
    "snakemake-storage-plugin-cached-http"
    " (+https://github.com/PyPSA/snakemake-storage-plugin-cached-http)"
)


def identify_downloads():
    from snakemake_storage_plugin_cached_http import StorageProvider

    if getattr(StorageProvider.client, "identifies_downloads", False):
        return
    original = StorageProvider.client

    @asynccontextmanager
    async def client(self):
        async with original(self) as c:
            if c.headers.get("User-Agent", "").startswith("python-httpx"):
                c.headers["User-Agent"] = USER_AGENT
            yield c

    client.identifies_downloads = True
    StorageProvider.client = client
