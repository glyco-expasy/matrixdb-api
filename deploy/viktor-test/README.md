# viktor-test.scify.io (shared server: MatrixDB next to the Viktor platform)

The GitHub Actions workflows of this repository and of matrixdb-ui deploy the **applications** here. The **data** (MongoDB
and Solr) comes from the MatrixDB release package: `deploy.sh check`, `mongo`, `solr`, `switch` with `API_DIR=<DEPLOY_PATH>/api`.

MatrixDB gets its **own hostname** (for example `matrixdb-test.scify.io`, DNS pointing at this server). The host's Caddy,
which already serves the other app, terminates TLS for it. This stack has no proxy of its own.

## Server layout

```
<DEPLOY_PATH>/api    this repository (shipped by the workflow) + .env (written by the workflow, see below)
<DEPLOY_PATH>/ui     matrixdb-ui (shipped by its workflow)
```

Docker and the compose plugin >= 2.24 must be installed. Loopback ports used by this stack: 8000 (API), 8081 (UI), 8983
(Solr), 27018 (MongoDB). MongoDB and Solr have no authentication: never publish them beyond 127.0.0.1.

## One-time setup

1. A deploy user in the `docker` group (that is root-equivalent on the host: use a key only for this workflow).
2. `<DEPLOY_PATH>/api/.env` is written by the workflow on every deploy (`SITE_URL` gives `CORS_ORIGINS`):
   ```
   DATABASE_URL=mongodb://mongo:27017
   SOLR_URL=http://solr:8983
   CORS_ORIGINS=https://matrixdb-test.scify.io
   COMPOSE_FILE=docker-compose.yml:deploy/viktor-test/docker-compose.override.yml   # makes deploy.sh use the override too
   PRIMARY_DATABASE_NAME=matrixdb-5_0-pre-prod      # only written when missing
   SECONDARY_DATABASE_NAME=matrixdb-5_0-pre-prod    # only written when missing
   ```
   The two database names are left alone once they exist: `deploy.sh switch` changes them when a release is loaded, and an app
   deploy must not undo that. Nothing in this file is secret. (`SOLR_URL` has no `/solr`: the API appends `/solr/biomolecules`.)
3. A site block in the host's Caddyfile (`/etc/caddy/Caddyfile`), then `sudo systemctl reload caddy`. `/api/*` and
   `/psicquic/*` (the PSICQUIC REST service) go to the API unchanged, because its routes start with those prefixes:
   ```
   matrixdb-test.scify.io {
   	encode gzip
   	header X-Robots-Tag "noindex"      # test copy: keep it out of search results
   	handle /api/* {
   		reverse_proxy 127.0.0.1:8000
   	}
   	handle {
   		reverse_proxy 127.0.0.1:8081
   	}
   }
   ```
4. Repository settings, environment `testing` (add required reviewers there if you want an approval before each deploy):
   - secrets `DEPLOY_HOST` (viktor-test.scify.io, the SSH host), `DEPLOY_USER`, `DEPLOY_SSH_KEY` (private key),
     `DEPLOY_KNOWN_HOSTS` (the output of `ssh-keyscan -t ed25519 viktor-test.scify.io`, checked against the server's real key)
   - variables `DEPLOY_PATH` (for example `/opt/matrixdb`) and `SITE_URL` (`https://matrixdb-test.scify.io`)
5. Run the matrixdb-ui workflow first (or turn off the API smoke test), then this one, then load the data.

Caddy asks Let's Encrypt for the certificate when the first request for the new hostname arrives, so the DNS record must exist before.
