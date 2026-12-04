"""
Sitemaps for search engines: an index at /api/sitemap.xml and one file per chunk of entity pages.

The pages listed are those of the web app (SITE_URL), not of the API:
- every biomolecule that is not obsolete,
- every interaction with direct experimental support (predicted-only interactions are left out: thin pages),
- every publication MatrixDB holds,
- the static pages.
A sitemap file may hold at most 50,000 URLs, so each kind is cut into chunks of SITEMAP_CHUNK_SIZE.
"""
import math
import os
from urllib.parse import quote
from xml.sax.saxutils import escape

from flask import Response

SITE_URL = os.getenv("SITE_URL", "https://matrixdb.univ-lyon1.fr").rstrip("/")
SITEMAP_CHUNK_SIZE = 45000
# search engines fetch these daily at most; the data change only at a release
CACHE_SECONDS = 24 * 3600

STATIC_PATHS = ["/", "/about", "/naming", "/help", "/statistics", "/networks", "/download"]

# kind -> (collection, query, page path)
KINDS = {
    "biomolecules": ("biomolecules", {"obsolete": {"$ne": True}}, "/biomolecule/"),
    "associations": (
        "interactions",
        {"$or": [
            {"experiments.direct.binary.0": {"$exists": True}},
            {"experiments.direct.spoke_expanded_from.0": {"$exists": True}},
        ]},
        "/association/",
    ),
    "publications": ("publications", {}, "/publication/"),
}

HEADER = '<?xml version="1.0" encoding="UTF-8"?>\n'


def _xml_response(body):
    response = Response(body, mimetype="application/xml")
    response.headers["Cache-Control"] = f"public, max-age={CACHE_SECONDS}"
    return response


def _page_url(path):
    return escape(SITE_URL + path)


def register_sitemap_routes(app, cache, database_manager):

    @cache.memoize(timeout=CACHE_SECONDS)
    def chunk_counts():
        database = database_manager.get_primary_connection()
        return {
            kind: math.ceil(database[collection].count_documents(query) / SITEMAP_CHUNK_SIZE)
            for kind, (collection, query, _) in KINDS.items()
        }

    @app.route("/api/sitemap.xml", methods=["GET"])
    def sitemap_index():
        entries = [f"{SITE_URL}/api/sitemaps/pages.xml"]
        for kind, chunks in chunk_counts().items():
            entries += [f"{SITE_URL}/api/sitemaps/{kind}-{chunk}.xml" for chunk in range(1, chunks + 1)]
        body = HEADER + '<sitemapindex xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n'
        body += "".join(f"  <sitemap><loc>{escape(url)}</loc></sitemap>\n" for url in entries)
        body += "</sitemapindex>\n"
        return _xml_response(body)

    @app.route("/api/sitemaps/pages.xml", methods=["GET"])
    def sitemap_static_pages():
        body = HEADER + '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n'
        body += "".join(f"  <url><loc>{_page_url(path)}</loc></url>\n" for path in STATIC_PATHS)
        body += "</urlset>\n"
        return _xml_response(body)

    @app.route("/api/sitemaps/<kind>-<int:chunk>.xml", methods=["GET"])
    def sitemap_chunk(kind, chunk):
        if kind not in KINDS or chunk < 1 or chunk > chunk_counts().get(kind, 0):
            return Response("Not found", status=404, mimetype="text/plain")
        collection, query, page_path = KINDS[kind]
        cursor = (database_manager.get_primary_connection()[collection]
                  .find(query, {"_id": 0, "id": 1})
                  .sort("_id", 1)  # always indexed (id is not, in every collection), and stable between requests
                  .skip((chunk - 1) * SITEMAP_CHUNK_SIZE)
                  .limit(SITEMAP_CHUNK_SIZE))

        def generate():
            yield HEADER + '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n'
            for document in cursor:
                if document.get("id"):
                    yield f"  <url><loc>{_page_url(page_path + quote(str(document['id']), safe=''))}</loc></url>\n"
            yield "</urlset>\n"

        return _xml_response(generate())
