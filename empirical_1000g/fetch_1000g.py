"""STEP 0 - fetch the two analysis regions from 1000 Genomes Phase 3 (GRCh37).

Slices two regions directly from the public EBI FTP release with tabix (no full
chromosome download), keeps biallelic SNPs at pooled MAF >= 0.01, and writes a
single bundle data/H_all.npz holding:

    H       int8  (n_SNP, n_hap)   0/1 phased haplotype matrix (allele "1" = ALT)
    POS     int32 (n_SNP,)         GRCh37 position of each SNP
    REGION  <U8   (n_SNP,)         region name per SNP ("MHC" / "NEGR1")
    CHROM   <U2   (n_SNP,)         chromosome per SNP
    supcol  <U3   (n_hap,)         super-population label per haplotype

The pooled panel is all 2,504 individuals = 5,008 haplotypes (5 super-pops),
matching the existing Methods text.

Usage:  python fetch_1000g.py            (uses cached region slices if present)
        python fetch_1000g.py --refetch  (re-slice from FTP)
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]  # repo root (script lives in empirical_1000g/)
DATA = REPO / "data"
PANEL = DATA / "thousand_g" / "integrated_call_samples_v3.20130502.ALL.panel"
OUT_NPZ = DATA / "H_all.npz"

# rare-common pairs are the whole point; 0.10 would hide them.
MAF = 0.01

KGP = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502"
VCF_TEMPLATE = "ALL.chr{chrom}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"

# region name -> (chrom, start, end)  GRCh37/hg19
REGIONS = {
    "MHC":   ("6", 29_700_000, 33_100_000),
    "NEGR1": ("1", 71_500_000, 73_000_000),  # NEGR1 gene ~71.86-72.75 Mb
}


# htslib remote-https tabix is unreliable in this environment (libcurl error 81),
# but plain https byte-range downloads work. So download the full chromosome VCF
# (+ .tbi index) locally with wget -c (resumable, retried), then tabix LOCALLY.


def _wget(url: str, dest: Path):
    if dest.exists() and dest.stat().st_size > 0:
        print(f"      have {dest.name}")
        return
    print(f"      downloading {dest.name} ...", flush=True)
    subprocess.run(["wget", "-c", "--tries=20", "--timeout=60", "-q",
                    url, "-O", str(dest)], check=True)


def slice_region(name: str, chrom: str, start: int, end: int, refetch: bool) -> Path:
    """Ensure the full chromosome VCF (+index) is local, then tabix-slice the
       region into data/raw_<name>.vcf.gz."""
    local = DATA / f"raw_{name}.vcf.gz"
    if local.exists() and not refetch:
        print(f"  [{name}] using cached {local.name}")
        return local
    url = f"{KGP}/{VCF_TEMPLATE.format(chrom=chrom)}"
    full = DATA / f"full_chr{chrom}.vcf.gz"
    _wget(url, full)
    _wget(url + ".tbi", full.with_suffix(".gz.tbi"))
    region = f"{chrom}:{start}-{end}"
    print(f"  [{name}] local tabix slice {region} ...", flush=True)
    with open(local, "wb") as fh:
        tabix = subprocess.Popen(["tabix", "-h", str(full), region],
                                 stdout=subprocess.PIPE)
        bgzip = subprocess.Popen(["bgzip", "-c"], stdin=tabix.stdout, stdout=fh)
        tabix.stdout.close()
        bgzip.communicate()
        tabix.wait()
        if tabix.returncode != 0 or bgzip.returncode != 0:
            local.unlink(missing_ok=True)
            raise RuntimeError(f"local tabix/bgzip failed for {name} ({region})")
    return local


def _vcf_samples(vcf_gz: Path) -> list[str]:
    """Read the sample list from the #CHROM header of a bgzipped VCF."""
    proc = subprocess.Popen(["bcftools", "query", "-l", str(vcf_gz)],
                            stdout=subprocess.PIPE, text=True)
    out, _ = proc.communicate()
    return out.split()


def parse_region(vcf_gz: Path, maf: float):
    """Parse a bgzipped VCF slice -> (samples, positions, H) for biallelic SNPs
       passing pooled MAF >= maf. H is int8 (n_snp, 2*n_sample).

       Biallelic-SNP + pooled-MAF filtering is delegated to bcftools (AF computed
       from the genotypes of all samples), then phased GTs are parsed vectorized.
       1000G Phase 3 genotype VCFs are fully phased ('|') with FORMAT=GT only, so
       each sample field is exactly 3 chars ('a|b')."""
    samples = _vcf_samples(vcf_gz)
    view = subprocess.Popen(
        ["bcftools", "view", "-m2", "-M2", "-v", "snps",
         "-q", f"{maf}:minor", "-Ou", str(vcf_gz)],
        stdout=subprocess.PIPE)
    query = subprocess.Popen(
        ["bcftools", "query", "-f", "%POS[\t%GT]\n"],
        stdin=view.stdout, stdout=subprocess.PIPE, text=True)
    view.stdout.close()

    positions, rows = [], []
    nh = 2 * len(samples)
    for line in query.stdout:
        parts = line.rstrip("\n").split("\t")
        gts = parts[1:]
        buf = np.frombuffer("".join(gts).encode("ascii"), dtype=np.uint8)
        if buf.size != 3 * len(gts):
            continue  # unexpected GT width (multi-field); skip defensively
        buf = buf.reshape(-1, 3)
        hap = np.empty(nh, dtype=np.int8)
        hap[0::2] = (buf[:, 0] == ord("1"))
        hap[1::2] = (buf[:, 2] == ord("1"))
        positions.append(int(parts[0]))
        rows.append(hap)
    query.wait(); view.wait()
    H = np.array(rows, dtype=np.int8) if rows else np.empty((0, nh), np.int8)
    print(f"      biallelic SNPs kept (MAF>={maf}) = {H.shape[0]:,}")
    return samples, np.array(positions, dtype=np.int32), H


def main():
    refetch = "--refetch" in sys.argv
    panel = pd.read_csv(PANEL, sep="\t")
    super_of = dict(zip(panel["sample"], panel["super_pop"]))

    H_blocks, POS_blocks, REG_blocks, CHR_blocks = [], [], [], []
    supcol = None
    per_region_snps = {}

    for name, (chrom, start, end) in REGIONS.items():
        print(f"[{name}] chr{chrom}:{start:,}-{end:,}")
        vcf_gz = slice_region(name, chrom, start, end, refetch)
        samples, pos, H = parse_region(vcf_gz, MAF)
        if H.shape[0] == 0:
            raise RuntimeError(f"no SNPs parsed for {name}")
        # build per-hap super-pop labels (sample order from this VCF header)
        sup = np.empty(2 * len(samples), dtype="<U3")
        for i, s in enumerate(samples):
            sup[2 * i] = sup[2 * i + 1] = super_of.get(s, "UNK")
        if supcol is None:
            supcol = sup
        elif not np.array_equal(supcol, sup):
            raise RuntimeError("sample/haplotype order differs between regions")

        H_blocks.append(H)
        POS_blocks.append(pos)
        REG_blocks.append(np.full(H.shape[0], name, dtype="<U8"))
        CHR_blocks.append(np.full(H.shape[0], chrom, dtype="<U2"))
        per_region_snps[name] = H.shape[0]

    H = np.vstack(H_blocks)
    POS = np.concatenate(POS_blocks)
    REGION = np.concatenate(REG_blocks)
    CHROM = np.concatenate(CHR_blocks)

    np.savez_compressed(OUT_NPZ, H=H, POS=POS, REGION=REGION, CHROM=CHROM, supcol=supcol)

    print("\n" + "=" * 60)
    print("STEP 0 SUMMARY")
    print("=" * 60)
    print(f"MAF threshold           : {MAF}")
    print(f"haplotypes (pooled)     : {H.shape[1]:,}  ({H.shape[1]//2:,} individuals)")
    sup_counts = pd.Series(supcol).value_counts().sort_index()
    print("haplotypes per super-pop:")
    for s, c in sup_counts.items():
        print(f"    {s}: {c:,}")
    print("SNPs per region (MAF >= {:.2f}):".format(MAF))
    for name, (chrom, start, end) in REGIONS.items():
        print(f"    {name:6s} chr{chrom}:{start:,}-{end:,}  ->  {per_region_snps[name]:,} SNPs")
    print(f"total SNPs              : {H.shape[0]:,}")
    print(f"saved                   : {OUT_NPZ.relative_to(REPO)}")


if __name__ == "__main__":
    main()
