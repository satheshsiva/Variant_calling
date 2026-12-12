## How to Run & Test nextflow script.

Place both `nextflow.config` and `main.nf` inside your `variant_calling` directory. Before executing the workflow, verify that all input, reference, and database files defined in `nextflow.config` exist in their expected paths (alongside their index files). Run the pipeline from inside the `variant_calling` folder using nextflow run `main.nf`.

### Run with offline SnpEff (~20 seconds total):
```Bash
nextflow run main.nf --annotator snpeff
```

### Run with Ensembl VEP (default, matches your 4_Prioritization.md columns):
```Bash
nextflow run main.nf --annotator vep
```

### Run on a real patient/research VCF (skips GIAB benchmarking):
```Bash
nextflow run main.nf --raw_vcf sample.vcf.gz --run_benchmark false
```

### Resume from a cached checkpoint if a step is interrupted:
```Bash
nextflow run main.nf -resume
```

After completion, inspect `results/04_benchmark/giab_benchmark_metrics.txt` and `results/03_tables/candidate_clinical_variants.tsv` to verify that Nextflow reproduces your exact manual results.