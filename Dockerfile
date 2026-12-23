FROM node:22-alpine

WORKDIR /app

# Copy application code and precomputed local datasets (zero npm dependencies)
COPY package.json server.js ./
COPY public ./public
COPY data ./data
COPY scripts ./scripts

# Ensure persistent snapshot directory exists
RUN mkdir -p /app/data/snapshots

ENV NODE_ENV=production
ENV PORT=8080
EXPOSE 8080

HEALTHCHECK --interval=30s --timeout=5s --start-period=15s --retries=3 \
  CMD wget -qO- http://127.0.0.1:${PORT}/api/health >/dev/null || exit 1

CMD ["node", "server.js"]
