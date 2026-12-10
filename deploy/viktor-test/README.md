# viktor-test.scify.io (public test server)

The GitHub Actions workflows of this repository and of matrixdb-ui deploy the **applications** here. The **data** (MongoDB
and Solr) comes from the MatrixDB release package: `deploy.sh check`, `mongo`, `solr`, `switch` with `API_DIR=<DEPLOY_PATH>/api`.

## Server layout

```
<DEPLOY_PATH>/api    this repository (shipped by the workflow) + a server-side .env that is never overwritten
<DEPLOY_PATH>/ui     matrixdb-ui (shipped by its workflow)
```

Docker and the compose plugin >= 2.24 must be installed. Only 22, 80 and 443 may be open to the internet. MongoDB
(27018) and Solr (8983) are bound to the loopback and have no authentication: never publish them.

## One-time setup

1. A deploy user in the `docker` group (that is root-equivalent on the host: use a key only for this workflow).
2. `<DEPLOY_PATH>/api/.env` on the server:
   ```
   PRIMARY_DATABASE_NAME=matrixdb-5_0-pre-prod
   SECONDARY_DATABASE_NAME=matrixdb-5_0-pre-prod
   DATABASE_URL=mongodb://mongo:27017
   SOLR_URL=http://solr:8983
   CORS_ORIGINS=https://viktor-test.scify.io
   ```
   (`SOLR_URL` has no `/solr`: the API appends `/solr/biomolecules` itself).
3. Repository settings, environment `viktor-test` (add required reviewers there if you want an approval before each deploy):
   - secrets `DEPLOY_HOST` (viktor-test.scify.io), `DEPLOY_USER`, `DEPLOY_SSH_KEY` (private key), `DEPLOY_KNOWN_HOSTS`
     (the output of `ssh-keyscan -t ed25519 viktor-test.scify.io`, checked against the server's real key)
   - variable `DEPLOY_PATH` (for example `/opt/matrixdb`)
4. Run the matrixdb-ui workflow first (or turn off the smoke test), then this one, then load the data.

The DNS name must point at the server before the first start: Caddy asks Let's Encrypt for the certificate then.
