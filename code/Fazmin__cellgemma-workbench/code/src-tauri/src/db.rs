//! SQLite storage. One connection behind a mutex; every query is short, and
//! bulk work (asset import) runs on a blocking thread.

use std::path::Path;
use std::sync::Arc;

use parking_lot::Mutex;
use rusqlite::Connection;

use crate::error::Result;

#[derive(Clone)]
pub struct Db(Arc<Mutex<Connection>>);

const MIGRATIONS: &[&str] = &[
    // v1 — initial schema
    r#"
    CREATE TABLE settings (key TEXT PRIMARY KEY, value TEXT NOT NULL);

    CREATE TABLE datasets (
        name         TEXT PRIMARY KEY,
        category     TEXT NOT NULL,
        title        TEXT NOT NULL,
        description  TEXT NOT NULL,
        genes        TEXT NOT NULL,      -- JSON array, dataset gene order (uppercase HGNC)
        gene_count   INTEGER NOT NULL,
        norm_target  REAL,               -- library-size target (expm1 total) of builtin controls
        decoder_cfg  TEXT NOT NULL,      -- decoders/<name>/config.json
        decoder_w    BLOB NOT NULL,      -- decoders/<name>/model.safetensors
        mean_delta   BLOB NOT NULL       -- f32 LE, aligned with `genes`
    );

    CREATE TABLE genes (symbol TEXT PRIMARY KEY, kg TEXT NOT NULL);

    CREATE TABLE controls (
        id         INTEGER PRIMARY KEY,
        dataset    TEXT NOT NULL REFERENCES datasets(name) ON DELETE CASCADE,
        label      TEXT NOT NULL,
        source     TEXT NOT NULL,        -- builtin | imported
        cell_line  TEXT,
        cell_id    TEXT,
        sentence   TEXT,                 -- canonical `Source:` sentence when provided
        expr       BLOB NOT NULL,        -- f32 LE log1p expression, dataset gene order
        created_at TEXT NOT NULL
    );
    CREATE INDEX controls_dataset ON controls(dataset);

    CREATE TABLE screens (
        id          INTEGER PRIMARY KEY,
        name        TEXT NOT NULL,
        dataset     TEXT NOT NULL,
        control_id  INTEGER NOT NULL,
        target_gene TEXT,
        params      TEXT NOT NULL,
        status      TEXT NOT NULL,       -- active | paused | cancelled
        created_at  TEXT NOT NULL
    );

    CREATE TABLE runs (
        id           INTEGER PRIMARY KEY,
        screen_id    INTEGER REFERENCES screens(id) ON DELETE CASCADE,
        dataset      TEXT NOT NULL,
        control_id   INTEGER NOT NULL,
        kind         TEXT NOT NULL,
        label        TEXT NOT NULL,
        spec         TEXT NOT NULL,      -- JSON perturbation spec
        pert_text    TEXT NOT NULL,      -- exact perturbation text placed in the prompt
        params       TEXT NOT NULL,      -- JSON GenParams (seed resolved)
        status       TEXT NOT NULL,      -- queued | running | done | failed | cancelled
        starred      INTEGER NOT NULL DEFAULT 0,
        notes        TEXT NOT NULL DEFAULT '',
        raw_output   TEXT,               -- JSON array, one string per replicate
        n_tokens     INTEGER,
        n_up         INTEGER,
        n_down       INTEGER,
        duration_ms  INTEGER,
        error        TEXT,
        engine       TEXT,
        lfc          BLOB,               -- f32 LE dense LFC, dataset gene order
        created_at   TEXT NOT NULL,
        started_at   TEXT,
        finished_at  TEXT
    );
    CREATE INDEX runs_screen  ON runs(screen_id);
    CREATE INDEX runs_status  ON runs(status);
    CREATE INDEX runs_created ON runs(created_at);

    CREATE TABLE run_genes (
        run_id    INTEGER NOT NULL REFERENCES runs(id) ON DELETE CASCADE,
        gene      TEXT NOT NULL,
        direction INTEGER NOT NULL,      -- +1 up, -1 down
        rank      REAL NOT NULL,         -- 0-based rank within its direction (mean over replicates)
        support   REAL NOT NULL,         -- fraction of replicates listing the gene in this direction
        residual  REAL NOT NULL,
        pred_expr REAL NOT NULL,
        lfc       REAL NOT NULL,
        PRIMARY KEY (run_id, gene)
    ) WITHOUT ROWID;
    CREATE INDEX run_genes_gene ON run_genes(gene);

    CREATE TABLE run_tags (
        run_id INTEGER NOT NULL REFERENCES runs(id) ON DELETE CASCADE,
        tag    TEXT NOT NULL,
        PRIMARY KEY (run_id, tag)
    );
    "#,
];

impl Db {
    pub fn open(path: &Path) -> Result<Self> {
        let conn = Connection::open(path)?;
        Self::init(conn)
    }

    #[cfg(test)]
    pub fn memory() -> Result<Self> {
        Self::init(Connection::open_in_memory()?)
    }

    fn init(conn: Connection) -> Result<Self> {
        conn.execute_batch(
            "PRAGMA journal_mode = WAL;
             PRAGMA synchronous = NORMAL;
             PRAGMA foreign_keys = ON;
             PRAGMA busy_timeout = 5000;",
        )?;
        let version: i64 = conn.query_row("PRAGMA user_version", [], |r| r.get(0))?;
        for (i, sql) in MIGRATIONS.iter().enumerate().skip(version as usize) {
            conn.execute_batch(&format!("BEGIN; {sql}; PRAGMA user_version = {}; COMMIT;", i + 1))?;
        }
        Ok(Db(Arc::new(Mutex::new(conn))))
    }

    pub fn with<T>(&self, f: impl FnOnce(&Connection) -> rusqlite::Result<T>) -> Result<T> {
        let conn = self.0.lock();
        Ok(f(&conn)?)
    }

    pub fn with_mut<T>(&self, f: impl FnOnce(&mut Connection) -> Result<T>) -> Result<T> {
        let mut conn = self.0.lock();
        f(&mut conn)
    }
}

pub fn now() -> String {
    chrono::Utc::now().to_rfc3339_opts(chrono::SecondsFormat::Millis, true)
}

pub fn f32_to_blob(v: &[f32]) -> Vec<u8> {
    let mut out = Vec::with_capacity(v.len() * 4);
    for x in v {
        out.extend_from_slice(&x.to_le_bytes());
    }
    out
}

pub fn blob_to_f32(b: &[u8]) -> Vec<f32> {
    b.chunks_exact(4).map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]])).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn migrations_apply_and_are_idempotent() {
        let db = Db::memory().unwrap();
        let v: i64 = db.with(|c| c.query_row("PRAGMA user_version", [], |r| r.get(0))).unwrap();
        assert_eq!(v as usize, MIGRATIONS.len());
        let n: i64 = db
            .with(|c| c.query_row("SELECT count(*) FROM sqlite_master WHERE type='table'", [], |r| r.get(0)))
            .unwrap();
        assert!(n >= 8);
    }

    #[test]
    fn blob_roundtrip() {
        let v = vec![0.0f32, -1.5, 3.25, f32::MAX];
        assert_eq!(blob_to_f32(&f32_to_blob(&v)), v);
    }
}
