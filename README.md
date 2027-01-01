# MatrixDB API

API to interface the matrixdb data to outside world

# Run locally

1. Create a python venv `python3 -m venv . `
2. Initialize the venv `source bin/activate`
3. Install the requirements `pip install -r requirements.txt` 
# PSICQUIC service

`/psicquic/webservices/current/search/` is the PSICQUIC REST service that the EBI PSICQUIC registry lists for MatrixDB
(see `src/matrixdb/api/psicquic.py`): `version`, `formats`, `query/<MIQL>`, `interactor/<id>`, `interaction/<id>`, with
`format=tab25|tab26|tab27|count`, `firstResult` and `maxResults` (at most 2500 rows per request). One MITAB row per experiment
supporting a binary association; predicted-only associations are not served. The reverse proxy must send `/psicquic/*` to the
API, as it does `/api/*`. Examples:

    curl 'https://matrixdb.expasy.org/psicquic/webservices/current/search/query/*?format=count'
    curl 'https://matrixdb.expasy.org/psicquic/webservices/current/search/interactor/P12109?format=tab27'
    curl 'https://matrixdb.expasy.org/psicquic/webservices/current/search/query/species:human%20AND%20detmethod:"MI:0921"?format=count'
