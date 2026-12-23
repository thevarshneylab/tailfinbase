# Self-Hosting TailFinBase

TailFinBase is a standalone **zero-dependency** Node.js (`>=20`) web application (**~89 MB** including all local precomputed shards). It requires **no database**, **no login/auth**, **no cookies/trackers**, and **no cloud vendor lock-in**.

## Option 1: Docker Compose (Recommended)

```bash
tar -xzf tailfinbase-selfhost.tar.gz
cd tailfinbase
docker compose up -d --build
```

Verify it is running:
```bash
curl http://localhost:8080/api/health
```

Frozen report snapshots (`/?snap=<id>`) are persisted automatically in the `tailfinbase_snapshots` Docker volume (`/app/data/snapshots`).

### Add HTTPS with a Custom Domain (Caddy)
1. Point your domain (e.g., `tailfinbase.yourlab.org`) to your server's IP.
2. Edit `Caddyfile` with your real domain.
3. Run:
   ```bash
   caddy run --config Caddyfile
   ```

## Option 2: Bare Node.js (Linux Server / Lab VM)

Requires Node.js 20+ (22 LTS recommended).

```bash
tar -xzf tailfinbase-selfhost.tar.gz
cd tailfinbase
PORT=8080 node server.js
```

Run tests:
```bash
npm test
```

### Keep Running with systemd (`/etc/systemd/system/tailfinbase.service`)
```ini
[Unit]
Description=TailFinBase Web Server
After=network.target

[Service]
Type=simple
WorkingDirectory=/opt/tailfinbase
Environment=NODE_ENV=production
Environment=PORT=8080
ExecStart=/usr/bin/node /opt/tailfinbase/server.js
Restart=always
RestartSec=5

[Install]
WantedBy=multi-user.target
```

Then enable and start:
```bash
sudo systemctl daemon-reload
sudo systemctl enable --now tailfinbase
```

## Option 3: Managed Node.js Hosts (Render, Railway, Fly.io, DigitalOcean App Platform)

- **Build command:** *(none needed — zero npm dependencies)*
- **Start command:** `node server.js` (or `npm start`)
- **Port:** reads `process.env.PORT` (defaults to `3000`)
- **Persistent storage:** optionally attach a volume at `/app/data/snapshots` so frozen `?snap=<id>` reports persist across redeploys.

## Periodic Local Data Refresh (Optional)

To refresh local shards weekly/biweekly via cron:
```cron
0 3 * * 0 cd /opt/tailfinbase && /usr/bin/npm run refresh-data >> /var/log/tailfinbase-refresh.log 2>&1
```

## Network & Privacy Notes
- Outbound HTTPS is used for live clinical/genomics APIs (`Ensembl`, `Alliance`, `MyVariant.info`, `IMPC`, `Monarch`, `PubMed`, `OpenTargets`, `UniProt`, `Bgee`, `STRING`).
- VCF/TSV and GA4GH Phenopacket parsing happens client-side (zero-PHI).
- No login, registration, cookies, or third-party analytics scripts.
