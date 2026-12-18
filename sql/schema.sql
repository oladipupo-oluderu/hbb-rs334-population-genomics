DROP TABLE IF EXISTS genotypes;
DROP TABLE IF EXISTS variants;
DROP TABLE IF EXISTS samples;

CREATE TABLE samples (
    sample_id  TEXT PRIMARY KEY,
    pop        TEXT NOT NULL,
    super_pop  TEXT NOT NULL,
    gender     TEXT
);

CREATE TABLE variants (
    variant_id SERIAL PRIMARY KEY,
    chrom      TEXT NOT NULL,
    pos        INTEGER NOT NULL,
    ref        TEXT NOT NULL,
    alt        TEXT NOT NULL,
    UNIQUE (chrom, pos, ref, alt)
);

CREATE TABLE genotypes (
    variant_id INTEGER NOT NULL REFERENCES variants(variant_id),
    sample_id  TEXT    NOT NULL REFERENCES samples(sample_id),
    alt_count  SMALLINT,
    PRIMARY KEY (variant_id, sample_id)
);

CREATE INDEX idx_variants_pos ON variants (chrom, pos);
CREATE INDEX idx_genotypes_sample ON genotypes (sample_id);