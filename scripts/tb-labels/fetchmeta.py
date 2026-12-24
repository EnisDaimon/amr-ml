import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fetch import count, fetch

GENOME_FIELDS = ("genome_id","genome_name","taxon_id","species","strain","genome_status",
                 "isolation_country","collection_year","host_name","contigs","genome_length",
                 "contig_n50","gc_content","checkm_completeness","checkm_contamination")
rql = "and(eq(taxon_lineage_ids,1773),eq(public,true))"
n = count("genome", rql)
sys.stderr.write(f"{n} genomes match\n")
df = fetch("genome", rql, GENOME_FIELDS, limit=(n or 0)+1000)
df.to_csv("genome_meta.tsv", sep="\t", index=False)
sys.stderr.write(f"wrote {len(df)} -> genome_meta.tsv\n")
