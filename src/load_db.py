"""Load the HBB-region VCF and population panel into PostgreSQL."""
import getpass
import io
import os

import allel
import numpy as np
import pandas as pd
import psycopg2

VCF = "data/raw/hbb_region.vcf.gz"
PANEL = "data/raw/samples.panel"
SCHEMA = "sql/schema.sql"


def get_connection():
    password = os.environ.get("PGPASSWORD") or getpass.getpass("Postgres password: ")
    return psycopg2.connect(
        dbname="hbb_genomics", user="postgres", host="127.0.0.1",
        password=password, connect_timeout=10,
    )


def read_vcf():
    cs = allel.read_vcf(VCF, fields=[
        "samples", "variants/CHROM", "variants/POS", "variants/REF",
        "variants/ALT", "variants/is_snp", "calldata/GT",
    ])
    alt = cs["variants/ALT"]
    n_alt = (alt != "").sum(axis=1)
    keep = cs["variants/is_snp"] & (n_alt == 1)      # biallelic SNPs only

    variants = pd.DataFrame({
        "chrom": cs["variants/CHROM"][keep],
        "pos": cs["variants/POS"][keep],
        "ref": cs["variants/REF"][keep],
        "alt": alt[keep][:, 0],
    })
    gt = allel.GenotypeArray(cs["calldata/GT"][keep])
    alt_count = gt.to_n_alt(fill=-1)                  # copies of ALT; -1 = missing
    return cs["samples"], variants, alt_count


def read_panel():
    panel = pd.read_csv(PANEL, sep="\t")[["sample", "pop", "super_pop", "gender"]]
    return panel.rename(columns={"sample": "sample_id"})


def copy_df(cur, df, table):
    buf = io.StringIO()
    df.to_csv(buf, index=False, header=False)
    buf.seek(0)
    cols = ", ".join(df.columns)
    cur.copy_expert(f"COPY {table} ({cols}) FROM STDIN WITH (FORMAT csv)", buf)


def main():
    samples, variants, alt_count = read_vcf()
    panel = read_panel()
    assert set(samples) <= set(panel["sample_id"]), "VCF has samples missing from panel"

    conn = get_connection()
    try:
        with conn:
            with conn.cursor() as cur:
                with open(SCHEMA) as f:
                    cur.execute(f.read())
                copy_df(cur, panel, "samples")
                copy_df(cur, variants, "variants")

                cur.execute("SELECT variant_id, chrom, pos, ref, alt FROM variants")
                ids = pd.DataFrame(cur.fetchall(),
                                   columns=["variant_id", "chrom", "pos", "ref", "alt"])
                variants = variants.merge(ids, on=["chrom", "pos", "ref", "alt"], how="left")

                n_var, n_samp = alt_count.shape
                ac = pd.Series(alt_count.ravel()).astype("Int16")
                geno = pd.DataFrame({
                    "variant_id": np.repeat(variants["variant_id"].to_numpy(), n_samp),
                    "sample_id": np.tile(samples, n_var),
                    "alt_count": ac.mask(ac < 0),
                })
                copy_df(cur, geno, "genotypes")

                for table in ["samples", "variants", "genotypes"]:
                    cur.execute(f"SELECT COUNT(*) FROM {table}")
                    print(table, cur.fetchone()[0])
    finally:
        conn.close()


if __name__ == "__main__":
    main()